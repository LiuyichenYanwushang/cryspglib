//! Validated magnetic operation sets and spin-$1/2$ lifts.
//!
//! This module is the boundary between a numerical Hamiltonian symmetry test
//! and the crystallographic database machinery.  A caller first filters the
//! structural operations by the Hamiltonian covariance equation, then creates
//! a [`ValidatedMagneticOperationSet`].  Validation is deliberately strict:
//! database identification is attempted only after the surviving operations
//! induce a finite group on their indices under magnetic Seitz multiplication
//! and translation matching modulo the lattice. [`ValidatedMagneticOperationSet::with_scope`]
//! gives each such table a read-only view with scope-local quotient elements.

pub mod scoped;

use std::collections::HashMap;

use crate::api::{OperationKind, SymmetryOp, SymmetryOps};
use crate::mathfunc::{Mat3, Mat3I, Vec3, mat_get_determinant_d3};
use crate::seitz::{SeitzOp, compose_seitz};
use crate::symmetry::MagneticSymmetry;
use crate::{HallNumber, MagneticType, SymError};

const IDENTITY_ROTATION: Mat3I = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];

/// A witness-bearing failure while validating or identifying a magnetic
/// operation set.
///
/// Unlike the low-level [`SymError`] codes, these variants preserve the
/// offending operation indices (and, for closure, the missing product).  This
/// makes a failed Hamiltonian covariance check diagnosable without parsing a
/// log or mapping the failure to a sentinel group.
#[derive(Debug, Clone, thiserror::Error)]
pub enum MagneticOperationSetError {
    /// The comparison tolerance must be finite and lie below half a lattice
    /// period. This alone does not guarantee unique representatives.
    #[error("operation-set tolerance must be finite and lie in (0, 0.5), got {tolerance}")]
    InvalidTolerance { tolerance: f64 },
    /// A magnetic group cannot be represented by an empty operation set.
    #[error("magnetic operation set is empty")]
    Empty,
    /// An operation contains a non-finite fractional translation component.
    #[error(
        "operation {operation_index} has non-finite translation component {component}: {value}"
    )]
    NonFiniteTranslation {
        operation_index: usize,
        component: usize,
        value: f64,
    },
    /// The largest reduction error when normalization exceeds tolerance or changes the table.
    #[error(
        "normalizing operation {operation_index} component {component} from {value} to {normalized} loses translation precision"
    )]
    NormalizationLoss {
        operation_index: usize,
        component: usize,
        value: f64,
        normalized: f64,
    },
    /// A crystallographic rotation must be unimodular.
    #[error(
        "operation {operation_index} has rotation determinant {determinant}, expected +1 or -1"
    )]
    InvalidRotationDeterminant {
        operation_index: usize,
        determinant: i128,
    },
    /// Composing two otherwise unimodular integer rotations would leave the
    /// public `i32` matrix representation.
    #[error(
        "rotation product for operations {left_index} and {right_index} overflows i32 at ({row}, {column})"
    )]
    RotationProductOverflow {
        left_index: usize,
        right_index: usize,
        row: usize,
        column: usize,
    },
    /// Two entries represent the same magnetic coset operation.
    #[error(
        "operations {first_index} and {duplicate_index} are duplicates modulo a lattice translation"
    )]
    Duplicate {
        first_index: usize,
        duplicate_index: usize,
    },
    /// The unprimed identity $\{I|0\}$ is absent.
    #[error("operation set does not contain the unprimed identity")]
    MissingIdentity,
    /// The indexed operation lacks a two-sided inverse against the ideal
    /// identity or against its matched entry in the multiplication table.
    #[error("operation {operation_index} has no two-sided inverse in the set")]
    MissingInverse { operation_index: usize },
    /// A product is missing from the supplied set. The displayed translation
    /// is rounded to `f64`; matching does not rely on this rounded witness.
    #[error(
        "operation set is not closed: product of entries {left_index} and {right_index} is absent ({product:?})"
    )]
    NotClosed {
        left_index: usize,
        right_index: usize,
        product: SymmetryOp,
    },
    /// Two distinct entries both match the unprimed identity.
    #[error("operations {first_index} and {second_index} both match the unprimed identity")]
    AmbiguousIdentity {
        first_index: usize,
        second_index: usize,
    },
    /// An ordered product matches at least two different entries.
    #[error(
        "product of operations {left_index} and {right_index} matches both {first_index} and {second_index}"
    )]
    AmbiguousProduct {
        left_index: usize,
        right_index: usize,
        first_index: usize,
        second_index: usize,
    },
    /// The identity candidate fails on the left or right of an operation.
    #[error(
        "identity candidate {identity_index} acting on operation {operation_index} \
         gives {left_product_index} on the left and {right_product_index} on the right"
    )]
    IdentityMismatch {
        identity_index: usize,
        operation_index: usize,
        left_product_index: usize,
        right_product_index: usize,
    },
    /// The two parenthesizations of a triple give different table entries.
    #[error(
        "multiplication is not associative at operations {left_index}, {middle_index}, {right_index}: \
         left grouping gives {left_product_index}, right grouping gives {right_product_index}"
    )]
    NotAssociative {
        left_index: usize,
        middle_index: usize,
        right_index: usize,
        left_product_index: usize,
        right_product_index: usize,
    },
    /// The symmetry precision supplied to database identification is invalid.
    #[error("symmetry precision must be finite and positive, got {symprec}")]
    InvalidSymmetryPrecision { symprec: f64 },
    /// The optional structural-supergroup Hall provenance is out of range.
    #[error("structural-supergroup Hall number {hall_number} is outside 1..=530")]
    InvalidStructuralSupergroupHall { hall_number: usize },
    /// The family-space-group Hall setting could not be obtained from the
    /// time-reversal-erased spatial projection.
    #[error("failed to derive the family-space-group Hall setting: {source}")]
    FamilyHallDerivationFailed {
        #[source]
        source: SymError,
    },
    /// Magnetic database identification failed even with the derived family
    /// Hall setting.  In particular, UNI-setting ambiguity is propagated.
    #[error(
        "failed to identify magnetic group with derived family Hall {family_hall_number}: {source}"
    )]
    MagneticIdentificationFailed {
        family_hall_number: usize,
        #[source]
        source: SymError,
    },
}

/// Complete, setting-aware magnetic-space-group identification.
///
/// `family_hall_number` is derived from the spatial projections of the
/// *surviving Hamiltonian operations*.  `structural_supergroup_hall` is only
/// provenance: it records the group from which candidates were tested, and is
/// never supplied to magnetic identification as a parent-family hint.
#[derive(Debug, Clone)]
pub struct MagneticGroupIdentification {
    /// UNI magnetic-space-group number.
    pub uni_number: usize,
    /// Litvin magnetic-space-group number.
    pub litvin_number: usize,
    /// Crystallographic family-space-group number in `1..=230`.
    pub spacegroup_number: usize,
    /// Magnetic group type (I, II, III, or IV).
    pub magnetic_type: MagneticType,
    /// BNS number, for example `"123.345"`.
    pub bns_number: String,
    /// OG number.
    pub og_number: String,
    /// Hall setting returned by magnetic database matching.
    pub hall_number: usize,
    /// Hall setting independently derived from the effective family group.
    pub family_hall_number: usize,
    /// Hall setting of the original structural supergroup, if supplied.
    pub structural_supergroup_hall: Option<usize>,
    /// Input-to-standard transformation returned by magnetic identification.
    pub transformation_matrix: Mat3,
    /// Origin shift accompanying [`Self::transformation_matrix`].
    pub origin_shift: Vec3,
    /// Cartesian rotation aligning the standardized lattice.
    pub std_rotation_matrix: Mat3,
}

/// An owned magnetic operation set whose group axioms have been checked.
///
/// Operations act on fractional coordinates by
///
/// $$
/// g\mathbf{x}=W_g\mathbf{x}+\mathbf{w}_g,
/// \qquad W_g\in GL(3,\mathbb{Z}),
/// $$
///
/// and carry a time-reversal bit $\epsilon_g\in\{0,1\}$. The exact
/// crystallographic equivalence relation is
///
/// $$
/// (W,\mathbf{w},\epsilon)\sim(W',\mathbf{w}',\epsilon')
/// \iff W=W',\;\epsilon=\epsilon',\;
/// \mathbf{w}-\mathbf{w}'\in\mathbb{Z}^3,
/// $$
///
/// Each translation difference must be within the construction tolerance of
/// an integer. Matching uses the supplied binary values, including the low
/// bits of products and sums, under the Seitz composition law:
///
/// $$
/// \{W_1|\mathbf{w}_1\}\{W_2|\mathbf{w}_2\}
/// =\{W_1W_2|\mathbf{w}_1+W_1\mathbf{w}_2\},\qquad
/// \epsilon_{12}=\epsilon_1\mathbin{\mathrm{xor}}\epsilon_2.
/// $$
///
/// Every ordered product must match exactly one supplied representative.
/// The resulting index table has a two-sided unprimed identity, two-sided
/// inverses and exact associativity. These statements concern the table:
/// tolerance matching is not transitive. The returned $[0,1)$ representatives
/// must match the inputs within tolerance and induce the same table. They are
/// not snapped to ideal group elements. No independent spin rotations or spinor
/// phases are certified.
#[derive(Debug, Clone)]
pub struct ValidatedMagneticOperationSet {
    operations: SymmetryOps,
    tolerance: f64,
    identity_index: usize,
    inverse_indices: Vec<usize>,
    multiplication_table: Vec<Vec<usize>>,
}

impl ValidatedMagneticOperationSet {
    /// Validate and take an owned copy of `operations`.
    ///
    /// `tolerance` is used only for fractional translations modulo integer
    /// lattice vectors; rotations and time-reversal flags are compared
    /// exactly.  Every failure reports a witness through
    /// [`MagneticOperationSetError`].
    pub fn try_from_symmetry_ops(
        operations: &SymmetryOps,
        tolerance: f64,
    ) -> Result<Self, MagneticOperationSetError> {
        if !tolerance.is_finite() || tolerance <= 0.0 || tolerance >= 0.5 {
            return Err(MagneticOperationSetError::InvalidTolerance { tolerance });
        }
        if operations.is_empty() {
            return Err(MagneticOperationSetError::Empty);
        }

        let mut normalized = Vec::with_capacity(operations.len());
        let mut largest_error = 0.0;
        let mut loss = None;
        for (operation_index, mut operation) in operations.iter().copied().enumerate() {
            for (component, t) in operation.translation.iter_mut().enumerate() {
                let value = *t;
                if !value.is_finite() {
                    return Err(MagneticOperationSetError::NonFiniteTranslation {
                        operation_index,
                        component,
                        value,
                    });
                }
                let (fraction, error) = normalize_fractional(value);
                *t = fraction;
                if error.abs() > largest_error {
                    largest_error = error.abs();
                    loss = Some(MagneticOperationSetError::NormalizationLoss {
                        operation_index,
                        component,
                        value,
                        normalized: fraction,
                    });
                }
            }
            let determinant = determinant_i128(&operation.rotation);
            if determinant != 1 && determinant != -1 {
                return Err(MagneticOperationSetError::InvalidRotationDeterminant {
                    operation_index,
                    determinant,
                });
            }
            normalized.push(operation);
        }

        let group = Self::validate_reduced(normalized, tolerance)?;
        if let Some(error) = loss {
            // An integer rotation can amplify even an in-tolerance normalization error.
            let signed = operations
                .iter()
                .map(|&op| SymmetryOp {
                    translation: op.translation.map(f64::fract),
                    ..op
                })
                .collect();
            let original = Self::validate_reduced(signed, tolerance)?;
            if largest_error > tolerance
                || original.multiplication_table != group.multiplication_table
            {
                return Err(error);
            }
        }
        Ok(group)
    }

    fn validate_reduced(
        normalized: Vec<SymmetryOp>,
        tolerance: f64,
    ) -> Result<Self, MagneticOperationSetError> {
        // Bucket only on exact data. Within each bucket preserve input order
        // for deterministic duplicate and product witnesses.
        let mut buckets: HashMap<(Mat3I, OperationKind), Vec<usize>> = HashMap::new();
        for (duplicate_index, operation) in normalized.iter().enumerate() {
            let bucket = buckets
                .entry((operation.rotation, operation.kind()))
                .or_default();
            for &first_index in bucket.iter() {
                if operations_equivalent(&normalized[first_index], operation, tolerance, false) {
                    return Err(MagneticOperationSetError::Duplicate {
                        first_index,
                        duplicate_index,
                    });
                }
            }
            bucket.push(duplicate_index);
        }

        let identity = SymmetryOp {
            rotation: IDENTITY_ROTATION,
            translation: [0.0; 3],
            time_reversal: false,
        };
        let mut identities = (0..normalized.len()).filter(|&index| {
            operations_equivalent(&normalized[index], &identity, tolerance, false)
        });
        let identity_index = identities
            .next()
            .ok_or(MagneticOperationSetError::MissingIdentity)?;

        // `compose_seitz` intentionally uses the library-wide `i32` rotation
        // representation.  Prove its integer arithmetic representable before
        // calling it so adversarial, but unimodular, matrices cannot trigger a
        // debug-overflow panic.
        for (left_index, left) in normalized.iter().enumerate() {
            for (right_index, right) in normalized.iter().enumerate() {
                ensure_rotation_product_representable(
                    &left.rotation,
                    &right.rotation,
                    left_index,
                    right_index,
                )?;
            }
        }

        // Keep the original inverse test against {I|0} and its diagnostic
        // priority. An approximate identity representative can differ from
        // {I|0}, so this cannot replace checking inverses in the final table.
        let is_identity_product = |a: &SymmetryOp, b: &SymmetryOp| {
            a.kind() == b.kind()
                && compose(a, b).rotation == IDENTITY_ROTATION
                && product_translation_matches(a, b, identity.translation, tolerance)
        };
        for (operation_index, operation) in normalized.iter().enumerate() {
            let has_inverse = normalized.iter().any(|candidate| {
                is_identity_product(operation, candidate)
                    && is_identity_product(candidate, operation)
            });
            if !has_inverse {
                return Err(MagneticOperationSetError::MissingInverse { operation_index });
            }
        }

        // A missing product still takes precedence over newly diagnosed
        // ambiguities. Never use a provisional match to certify group laws.
        let mut ambiguity =
            identities.next().map(
                |second_index| MagneticOperationSetError::AmbiguousIdentity {
                    first_index: identity_index,
                    second_index,
                },
            );
        let mut multiplication_table = Vec::with_capacity(normalized.len());
        for (left_index, left) in normalized.iter().enumerate() {
            let mut row = Vec::with_capacity(normalized.len());
            for (right_index, right) in normalized.iter().enumerate() {
                let product = compose(left, right);
                let mut matches = buckets
                    .get(&(product.rotation, product.kind()))
                    .into_iter()
                    .flatten()
                    .copied()
                    .filter(|&index| {
                        product_translation_matches(
                            left,
                            right,
                            normalized[index].translation,
                            tolerance,
                        )
                    });
                let first_index = matches.next().ok_or(MagneticOperationSetError::NotClosed {
                    left_index,
                    right_index,
                    product,
                })?;
                if ambiguity.is_none()
                    && let Some(second_index) = matches.next()
                {
                    ambiguity = Some(MagneticOperationSetError::AmbiguousProduct {
                        left_index,
                        right_index,
                        first_index,
                        second_index,
                    });
                }
                row.push(first_index);
            }
            multiplication_table.push(row);
        }
        if let Some(error) = ambiguity {
            return Err(error);
        }
        let inverse_indices = validate_group_laws(&multiplication_table, identity_index)?;

        Ok(Self {
            operations: SymmetryOps {
                operations: normalized,
            },
            tolerance,
            identity_index,
            inverse_indices,
            multiplication_table,
        })
    }

    /// Borrow the normalized, validated operations.
    pub fn operations(&self) -> &SymmetryOps {
        &self.operations
    }

    /// Number of magnetic operations.
    pub fn len(&self) -> usize {
        self.operations.len()
    }

    /// A validated group is never empty; this method exists for collection
    /// API symmetry and always returns `false`.
    pub fn is_empty(&self) -> bool {
        false
    }

    /// Translation-equivalence tolerance used during validation.
    pub fn tolerance(&self) -> f64 {
        self.tolerance
    }

    /// Index of the two-sided unprimed identity in [`Self::operations()`].
    pub fn identity_index(&self) -> usize {
        self.identity_index
    }

    /// Two-sided inverse in the matched index table, not an inverse computed
    /// from idealized translations. An out-of-range index gives `None`.
    pub fn inverse_index(&self, index: usize) -> Option<usize> {
        self.inverse_indices.get(index).copied()
    }

    /// Index of the unique matched product (apply `right` first, then `left`).
    /// Indices follow the input order; either index out of range gives `None`.
    pub fn product_index(&self, left: usize, right: usize) -> Option<usize> {
        self.multiplication_table.get(left)?.get(right).copied()
    }

    /// Identify the effective magnetic space group in a setting-safe way.
    ///
    /// First, time reversal is erased and equal spatial projections are
    /// deduplicated:
    ///
    /// $$
    /// F(M)=\left\{\{W_g|\mathbf{w}_g\}:g\in M\right\}.
    /// $$
    ///
    /// Because the input $M$ has already passed closure validation, $F(M)$ is
    /// its family space group.  Its Hall setting is derived using the supplied
    /// lattice and then passed to
    /// [`crate::magnetic_spacegroup::identify_with_parent_hall`].  This is
    /// crucial for Type-IV settings: the Hall number of a *larger structural
    /// group* is not generally the Hall number of $F(M)$ and therefore cannot
    /// safely disambiguate a UNI number.
    ///
    /// `structural_supergroup_hall` is retained only in the returned
    /// [`MagneticGroupIdentification`] as provenance.  It has no effect on the
    /// identification calculation.
    pub fn identify(
        &self,
        lattice: &Mat3,
        structural_supergroup_hall: Option<usize>,
        symprec: f64,
    ) -> Result<MagneticGroupIdentification, MagneticOperationSetError> {
        let structural_supergroup_hall = structural_supergroup_hall
            .map(|hall_number| {
                HallNumber::try_from(hall_number).map_err(|_| {
                    MagneticOperationSetError::InvalidStructuralSupergroupHall { hall_number }
                })
            })
            .transpose()?;
        self.identify_with_hall_number(lattice, structural_supergroup_hall, symprec)
    }

    /// Identify this group while carrying typed structural-setting provenance.
    ///
    /// The Hall number remains provenance only; the effective family setting
    /// is derived from the validated operations themselves.
    pub fn identify_with_hall_number(
        &self,
        lattice: &Mat3,
        structural_supergroup_hall: Option<HallNumber>,
        symprec: f64,
    ) -> Result<MagneticGroupIdentification, MagneticOperationSetError> {
        if !symprec.is_finite() || symprec <= 0.0 {
            return Err(MagneticOperationSetError::InvalidSymmetryPrecision { symprec });
        }
        let structural_supergroup_hall = structural_supergroup_hall.map(HallNumber::get);

        let family = self.family_spatial_projection();
        let rotations: Vec<_> = family.iter().map(|operation| operation.rotation).collect();
        let translations: Vec<_> = family
            .iter()
            .map(|operation| operation.translation)
            .collect();
        let family_hall_number =
            crate::identify_hall_number(&rotations, &translations, lattice, true, symprec)
                .map_err(
                    |source| MagneticOperationSetError::FamilyHallDerivationFailed { source },
                )?;

        let magnetic_symmetry = self.as_magnetic_symmetry();
        let dataset = crate::magnetic_spacegroup::identify_with_parent_hall(
            lattice,
            &magnetic_symmetry,
            Some(family_hall_number),
            symprec,
        )
        .map_err(
            |source| MagneticOperationSetError::MagneticIdentificationFailed {
                family_hall_number,
                source,
            },
        )?;
        let metadata = crate::msg_database::get_magnetic_spacegroup_type(dataset.uni_number);

        Ok(MagneticGroupIdentification {
            uni_number: dataset.uni_number,
            litvin_number: metadata.litvin_number,
            spacegroup_number: metadata.number,
            magnetic_type: dataset.msg_type,
            bns_number: metadata.bns_number.trim().to_string(),
            og_number: metadata.og_number.trim().to_string(),
            hall_number: dataset.hall_number,
            family_hall_number,
            structural_supergroup_hall,
            transformation_matrix: dataset.transformation_matrix,
            origin_shift: dataset.origin_shift,
            std_rotation_matrix: dataset.std_rotation_matrix,
        })
    }

    fn family_spatial_projection(&self) -> SymmetryOps {
        let mut operations: Vec<SymmetryOp> = Vec::with_capacity(self.len());
        for operation in self.operations.iter() {
            let projection = operation.with_kind(OperationKind::Unitary);
            if !operations
                .iter()
                .any(|existing| operations_equivalent(existing, &projection, self.tolerance, true))
            {
                operations.push(projection);
            }
        }
        SymmetryOps { operations }
    }

    fn as_magnetic_symmetry(&self) -> MagneticSymmetry {
        let mut symmetry = MagneticSymmetry::with_capacity(self.len());
        for operation in self.operations.iter() {
            symmetry.push(
                operation.rotation,
                operation.translation,
                operation.kind().time_reversal(),
            );
        }
        symmetry
    }
}

fn validate_group_laws(
    table: &[Vec<usize>],
    identity_index: usize,
) -> Result<Vec<usize>, MagneticOperationSetError> {
    for (operation_index, row) in table.iter().enumerate() {
        let left_product_index = table[identity_index][operation_index];
        let right_product_index = row[identity_index];
        if left_product_index != operation_index || right_product_index != operation_index {
            return Err(MagneticOperationSetError::IdentityMismatch {
                identity_index,
                operation_index,
                left_product_index,
                right_product_index,
            });
        }
    }

    let mut inverses = Vec::with_capacity(table.len());
    for (operation_index, row) in table.iter().enumerate() {
        let inverse = (0..table.len())
            .find(|&j| row[j] == identity_index && table[j][operation_index] == identity_index)
            .ok_or(MagneticOperationSetError::MissingInverse { operation_index })?;
        inverses.push(inverse);
    }

    check_associativity(table, identity_index)?;
    Ok(inverses)
}

fn check_associativity(
    table: &[Vec<usize>],
    identity_index: usize,
) -> Result<(), MagneticOperationSetError> {
    // P(a) says L_a L_b = L_(a*b) for every b, with L_a(x) = a*x.
    // The verified identity satisfies P. If P(a) and P(b) hold, for any c:
    // L_(a*b) L_c = L_a L_b L_c = L_a L_(b*c) = L_(a*(b*c)) = L_((a*b)*c).
    // Only function composition is assumed associative here: the last
    // equality uses P(a) at b, c. This proves P(a*b).
    // Thus we only need to check new generators explicitly. In a group
    // each one at least doubles the subgroup proved so far.
    let mut proved = vec![false; table.len()];
    proved[identity_index] = true;
    let mut pending = Vec::new();
    for (left_index, left_row) in table.iter().enumerate() {
        if proved[left_index] {
            continue;
        }
        for (middle_index, &left_middle) in left_row.iter().enumerate() {
            for (right_index, &middle_right) in table[middle_index].iter().enumerate() {
                let left_product_index = table[left_middle][right_index];
                let right_product_index = left_row[middle_right];
                if left_product_index != right_product_index {
                    return Err(MagneticOperationSetError::NotAssociative {
                        left_index,
                        middle_index,
                        right_index,
                        left_product_index,
                        right_product_index,
                    });
                }
            }
        }

        // Close the proved set under products in both orders. Each index
        // enters the work list at most once, for O(n²) total propagation.
        proved[left_index] = true;
        pending.push(left_index);
        while let Some(a) = pending.pop() {
            for (b, &ab) in table[a].iter().enumerate() {
                if proved[b] {
                    for product in [ab, table[b][a]] {
                        if !proved[product] {
                            proved[product] = true;
                            pending.push(product);
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let sum = a + b;
    let added = sum - a;
    (sum, (a - (sum - added)) + (b - added))
}

fn normalize_fractional(value: f64) -> (f64, f64) {
    let signed = value.fract();
    if signed < 0.0 {
        let (wrapped, error) = two_sum(1.0, signed);
        (if wrapped == 1.0 { 0.0 } else { wrapped }, error)
    } else {
        (signed.abs(), 0.0)
    }
}

// Nonoverlapping expansion: two translations, three split products, integer and tolerance.
#[derive(Clone, Copy)]
struct TranslationSum {
    parts: [f64; 10],
    len: usize,
}

impl TranslationSum {
    fn difference(a: f64, b: f64) -> Self {
        let mut parts = [0.0; 10];
        parts[0] = a;
        let mut sum = Self { parts, len: 1 };
        sum.add(-b);
        sum
    }

    fn add(&mut self, mut value: f64) {
        if value == 0.0 {
            return;
        }
        let mut len = 0;
        for i in 0..self.len {
            let (sum, error) = two_sum(value, self.parts[i]);
            if error != 0.0 {
                self.parts[len] = error;
                len += 1;
            }
            value = sum;
        }
        if value != 0.0 || len == 0 {
            self.parts[len] = value;
            len += 1;
        }
        self.len = len;
    }

    fn high(&self) -> f64 {
        self.parts[self.len - 1]
    }

    fn near_integer(self, tolerance: f64) -> bool {
        let high = self.high();
        if self.len == 1 {
            return (high - high.round()).abs() <= tolerance;
        }
        // Below 2^33 the tail is much smaller than half a cell, but can break a half-cell tie.
        [high.floor(), high.ceil()].into_iter().any(|integer| {
            let mut residual = self;
            residual.add(-integer);
            let sign = residual.high().signum();
            residual.add(-sign * tolerance);
            sign * residual.high() <= 0.0
        })
    }
}

fn product_translation_matches(
    left: &SymmetryOp,
    right: &SymmetryOp,
    target: Vec3,
    tolerance: f64,
) -> bool {
    left.rotation.iter().enumerate().all(|(axis, row)| {
        let mut sum = TranslationSum::difference(left.translation[axis], target[axis]);
        for (&k, t) in row.iter().zip(right.translation) {
            if k != 0 && t != 0.0 {
                let coefficient = f64::from(k);
                let product = coefficient * t;
                sum.add(product);
                if coefficient.abs() != 1.0 {
                    // Integer multiplication cannot create bits below the smallest subnormal.
                    sum.add(coefficient.mul_add(t, -product));
                }
            }
        }
        sum.near_integer(tolerance)
    })
}

fn determinant_i128(matrix: &Mat3I) -> i128 {
    let value = |row: usize, column: usize| i128::from(matrix[row][column]);
    value(0, 0) * (value(1, 1) * value(2, 2) - value(1, 2) * value(2, 1))
        + value(0, 1) * (value(1, 2) * value(2, 0) - value(1, 0) * value(2, 2))
        + value(0, 2) * (value(1, 0) * value(2, 1) - value(1, 1) * value(2, 0))
}

fn ensure_rotation_product_representable(
    left: &Mat3I,
    right: &Mat3I,
    left_index: usize,
    right_index: usize,
) -> Result<(), MagneticOperationSetError> {
    for (row, left_row) in left.iter().enumerate() {
        for (column, _) in right[0].iter().enumerate() {
            let products = (0..3).map(|inner| {
                i64::from(left_row[inner]).checked_mul(i64::from(right[inner][column]))
            });
            let mut sum = 0_i64;
            for product in products {
                let Some(product) = product else {
                    return Err(MagneticOperationSetError::RotationProductOverflow {
                        left_index,
                        right_index,
                        row,
                        column,
                    });
                };
                let Some(next_sum) = sum.checked_add(product) else {
                    return Err(MagneticOperationSetError::RotationProductOverflow {
                        left_index,
                        right_index,
                        row,
                        column,
                    });
                };
                sum = next_sum;
            }
            if i32::try_from(sum).is_err()
                || (0..3).any(|inner| left_row[inner].checked_mul(right[inner][column]).is_none())
            {
                return Err(MagneticOperationSetError::RotationProductOverflow {
                    left_index,
                    right_index,
                    row,
                    column,
                });
            }

            // Match the exact left-associative evaluation in
            // `mat_multiply_matrix_i3`, including intermediate additions.
            let first = left_row[0] * right[0][column];
            let second = left_row[1] * right[1][column];
            let third = left_row[2] * right[2][column];
            if first
                .checked_add(second)
                .and_then(|partial| partial.checked_add(third))
                .is_none()
            {
                return Err(MagneticOperationSetError::RotationProductOverflow {
                    left_index,
                    right_index,
                    row,
                    column,
                });
            }
        }
    }
    Ok(())
}

fn operations_equivalent(
    left: &SymmetryOp,
    right: &SymmetryOp,
    tolerance: f64,
    ignore_time_reversal: bool,
) -> bool {
    left.rotation == right.rotation
        && (ignore_time_reversal || left.kind() == right.kind())
        && left
            .translation
            .into_iter()
            .zip(right.translation)
            .all(|(a, b)| TranslationSum::difference(a, b).near_integer(tolerance))
}

fn compose(left: &SymmetryOp, right: &SymmetryOp) -> SymmetryOp {
    let left = SeitzOp::new(left.rotation, left.translation, left.kind().time_reversal());
    let right = SeitzOp::new(
        right.rotation,
        right.translation,
        right.kind().time_reversal(),
    );
    let (product, _) = compose_seitz(&left, &right);
    SymmetryOp::new(
        product.rot,
        product.trans,
        OperationKind::from_time_reversal(product.timerev),
    )
}

/// Failure to lift an orthogonal spatial transformation to spin $1/2$.
#[derive(Debug, Clone, thiserror::Error)]
pub enum SpinLiftError {
    /// The matrix-validation tolerance must be finite and positive.
    #[error("spin-lift tolerance must be finite and positive, got {tolerance}")]
    InvalidTolerance { tolerance: f64 },
    /// One matrix entry is NaN or infinite.
    #[error("matrix entry ({row}, {column}) is non-finite: {value}")]
    NonFiniteMatrixEntry {
        row: usize,
        column: usize,
        value: f64,
    },
    /// $Q^TQ$ differs from the identity beyond tolerance.
    #[error("matrix is not orthogonal; maximum |Q^T Q - I| is {max_residual}")]
    NotOrthogonal { max_residual: f64 },
    /// An orthogonal matrix must have determinant $+1$ or $-1$.
    #[error("matrix determinant {determinant} is not within tolerance of +1 or -1")]
    InvalidDeterminant { determinant: f64 },
    /// The quaternion extraction became numerically singular.
    #[error("failed to extract a finite normalized spin quaternion")]
    NumericalFailure,
}

/// Lift a Cartesian polar transformation to its axial spin-$1/2$ action.
///
/// The input is an orthogonal Cartesian matrix $Q\in O(3)$ acting on polar
/// vectors.  Spin is axial, so its proper rotation is
///
/// $$
/// R_{\mathrm{spin}}=(\det Q)Q\in SO(3).
/// $$
///
/// The returned coefficients are the normalized quaternion
/// $(q_0,q_x,q_y,q_z)$ in the Pauli convention
///
/// $$
/// U(Q)=q_0 I-i(q_x\sigma_x+q_y\sigma_y+q_z\sigma_z),
/// \qquad q_0^2+q_x^2+q_y^2+q_z^2=1.
/// $$
///
/// Thus a proper rotation by angle $\theta$ about the unit vector
/// $\hat{\mathbf n}$ gives
/// $q=(\cos\frac{\theta}{2},\hat{\mathbf n}\sin\frac{\theta}{2})$.
/// The double-cover sign is canonicalized by choosing the first non-negligible
/// component of $(q_0,q_x,q_y,q_z)$ positive.  For inversion $Q=-I$, axial
/// spin is unchanged and the result is `[1, 0, 0, 0]`.
///
/// # Errors
///
/// Every entry must be finite, $Q^TQ$ must agree with $I$, and $\det Q$ must
/// agree with $\pm1$, all to `tolerance`.
pub fn axial_spin_half_lift(matrix: &Mat3, tolerance: f64) -> Result<[f64; 4], SpinLiftError> {
    if !tolerance.is_finite() || tolerance <= 0.0 {
        return Err(SpinLiftError::InvalidTolerance { tolerance });
    }
    for (row, values) in matrix.iter().enumerate() {
        for (column, value) in values.iter().copied().enumerate() {
            if !value.is_finite() {
                return Err(SpinLiftError::NonFiniteMatrixEntry { row, column, value });
            }
        }
    }

    let mut max_residual = 0.0_f64;
    for row in 0..3 {
        for column in 0..3 {
            let dot = (0..3)
                .map(|index| matrix[index][row] * matrix[index][column])
                .sum::<f64>();
            let expected = f64::from(row == column);
            max_residual = max_residual.max((dot - expected).abs());
        }
    }
    if max_residual > tolerance {
        return Err(SpinLiftError::NotOrthogonal { max_residual });
    }

    let determinant = mat_get_determinant_d3(matrix);
    let determinant_sign = if (determinant - 1.0).abs() <= tolerance {
        1.0
    } else if (determinant + 1.0).abs() <= tolerance {
        -1.0
    } else {
        return Err(SpinLiftError::InvalidDeterminant { determinant });
    };
    let rotation = matrix.map(|row| row.map(|value| determinant_sign * value));
    let trace = rotation[0][0] + rotation[1][1] + rotation[2][2];

    let mut quaternion = if trace > 0.0 {
        let scale = 2.0 * (trace + 1.0).max(0.0).sqrt();
        if scale <= f64::EPSILON {
            return Err(SpinLiftError::NumericalFailure);
        }
        [
            0.25 * scale,
            (rotation[2][1] - rotation[1][2]) / scale,
            (rotation[0][2] - rotation[2][0]) / scale,
            (rotation[1][0] - rotation[0][1]) / scale,
        ]
    } else if rotation[0][0] > rotation[1][1] && rotation[0][0] > rotation[2][2] {
        let scale = 2.0
            * (1.0 + rotation[0][0] - rotation[1][1] - rotation[2][2])
                .max(0.0)
                .sqrt();
        if scale <= f64::EPSILON {
            return Err(SpinLiftError::NumericalFailure);
        }
        [
            (rotation[2][1] - rotation[1][2]) / scale,
            0.25 * scale,
            (rotation[0][1] + rotation[1][0]) / scale,
            (rotation[0][2] + rotation[2][0]) / scale,
        ]
    } else if rotation[1][1] > rotation[2][2] {
        let scale = 2.0
            * (1.0 + rotation[1][1] - rotation[0][0] - rotation[2][2])
                .max(0.0)
                .sqrt();
        if scale <= f64::EPSILON {
            return Err(SpinLiftError::NumericalFailure);
        }
        [
            (rotation[0][2] - rotation[2][0]) / scale,
            (rotation[0][1] + rotation[1][0]) / scale,
            0.25 * scale,
            (rotation[1][2] + rotation[2][1]) / scale,
        ]
    } else {
        let scale = 2.0
            * (1.0 + rotation[2][2] - rotation[0][0] - rotation[1][1])
                .max(0.0)
                .sqrt();
        if scale <= f64::EPSILON {
            return Err(SpinLiftError::NumericalFailure);
        }
        [
            (rotation[1][0] - rotation[0][1]) / scale,
            (rotation[0][2] + rotation[2][0]) / scale,
            (rotation[1][2] + rotation[2][1]) / scale,
            0.25 * scale,
        ]
    };

    let norm = quaternion
        .iter()
        .map(|value| value * value)
        .sum::<f64>()
        .sqrt();
    if !norm.is_finite() || norm <= f64::EPSILON {
        return Err(SpinLiftError::NumericalFailure);
    }
    for value in &mut quaternion {
        *value /= norm;
    }
    if quaternion
        .iter()
        .copied()
        .find(|component| component.abs() > tolerance)
        .is_some_and(|component| component < 0.0)
    {
        for value in &mut quaternion {
            *value = -*value;
        }
    }
    Ok(quaternion)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn identity(time_reversal: bool) -> SymmetryOp {
        SymmetryOp {
            rotation: IDENTITY_ROTATION,
            translation: [0.0; 3],
            time_reversal,
        }
    }

    fn ordinary_c2() -> SymmetryOps {
        SymmetryOps {
            operations: vec![
                identity(false),
                SymmetryOp {
                    rotation: [[-1, 0, 0], [0, -1, 0], [0, 0, 1]],
                    translation: [0.0; 3],
                    time_reversal: false,
                },
            ],
        }
    }

    fn x_translations(values: &[f64]) -> SymmetryOps {
        SymmetryOps {
            operations: values
                .iter()
                .map(|&x| SymmetryOp {
                    translation: [x, 0.0, 0.0],
                    ..identity(false)
                })
                .collect(),
        }
    }

    fn assert_quaternion_close(actual: [f64; 4], expected: [f64; 4]) {
        for (actual, expected) in actual.into_iter().zip(expected) {
            assert!((actual - expected).abs() < 1e-12, "{actual} != {expected}");
        }
    }

    #[test]
    fn validates_closed_ordinary_and_grey_groups() {
        let ordinary = ordinary_c2();
        let validated =
            ValidatedMagneticOperationSet::try_from_symmetry_ops(&ordinary, 1e-8).unwrap();
        assert_eq!(validated.len(), 2);
        validated.with_scope(|g| {
            assert!(g.unitary_kernel().eq(g.elements()));
            assert_eq!(g.antiunitary_coset().next(), None);
        });

        let grey = ordinary.grey_extension().unwrap();
        let validated = ValidatedMagneticOperationSet::try_from_symmetry_ops(&grey, 1e-8).unwrap();
        assert_eq!(validated.len(), 4);
    }

    #[test]
    fn scoped_quotient_follows_reordered_magnetic_database_operations() {
        let mut operations = SymmetryOps::from_magnetic_database(1005).unwrap();
        operations.operations.rotate_left(1);
        let set = ValidatedMagneticOperationSet::try_from_symmetry_ops(&operations, 1e-8).unwrap();
        set.with_scope(|g| {
            assert_eq!(g.elements().len(), operations.len());
            assert_eq!(g.identity().index(), operations.len() - 1);
            let unitary = (0..operations.len()).filter(|&i| !operations[i].time_reversal);
            let anti = (0..operations.len()).filter(|&i| operations[i].time_reversal);
            assert!(g.unitary_kernel().map(|x| x.index()).eq(unitary));
            assert!(g.antiunitary_coset().map(|x| x.index()).eq(anti));
            for (i, x) in g.elements().enumerate() {
                assert_eq!(x.index(), i);
                assert!(std::ptr::eq(g.operation(x), &set.operations()[i]));
                assert_eq!(Some(g.inverse(x).index()), set.inverse_index(i));
                assert_eq!(g.product(g.inverse(x), x), g.identity());
                for (j, y) in g.elements().enumerate() {
                    let xy = g.product(x, y);
                    assert_eq!(Some(xy.index()), set.product_index(i, j));
                    assert_eq!(
                        g.operation(xy).kind(),
                        operations[i].kind().compose(operations[j].kind())
                    );
                }
            }
        });
    }

    #[test]
    fn matches_noncommuting_magnetic_products_in_input_order() {
        // A reflection and a primed quarter translation generate eight entries.
        let mirror = [[-1, 0, 0], [0, 1, 0], [0, 0, 1]];
        let mut operations = SymmetryOps::default();
        for rotation in [mirror, IDENTITY_ROTATION] {
            for quarter in 0..4 {
                operations.operations.push(SymmetryOp {
                    rotation,
                    translation: [f64::from(quarter) / 4.0, 0.0, 0.0],
                    time_reversal: quarter & 1 != 0,
                });
            }
        }
        let offset = 1.0 / 4096.0;
        operations.operations[4].translation[0] = 2.0 + offset;
        let group =
            ValidatedMagneticOperationSet::try_from_symmetry_ops(&operations, 1e-3).unwrap();
        assert_eq!(group.identity_index(), 4);
        assert_eq!(group.operations().operations[4].translation[0], offset);
        group.with_scope(|g| {
            let primed_mirror = g.antiunitary_coset().next().unwrap();
            let square = g.product(primed_mirror, primed_mirror);
            assert_eq!(square, g.identity());
            assert_eq!(g.operation(square).translation[0], offset);
        });
        assert_eq!(group.inverse_index(5), Some(7));
        for left in 0..8 {
            let inverse = group.inverse_index(left).unwrap();
            assert_eq!(group.product_index(left, inverse), Some(4));
            assert_eq!(group.product_index(inverse, left), Some(4));
            for right in 0..8 {
                let block = if (left < 4) == (right < 4) { 4 } else { 0 };
                let shift = if left < 4 {
                    (left + 4 - right % 4) % 4
                } else {
                    (left + right) % 4
                };
                assert_eq!(group.product_index(left, right), Some(block + shift));
            }
        }
        assert_eq!(group.product_index(0, 8), None);
        assert_eq!(group.product_index(usize::MAX, 0), None);
        assert_eq!(group.inverse_index(usize::MAX), None);
    }

    #[test]
    fn checks_the_input_before_accepting_a_rounded_identity() {
        for x in [-1e-17, 1e-17] {
            let ops = x_translations(&[x]);
            assert!(matches!(
                ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, 1e-20),
                Err(MagneticOperationSetError::MissingIdentity)
            ));
            assert!(matches!(
                ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, 1e-17),
                Err(MagneticOperationSetError::MissingInverse { operation_index: 0 })
            ));
            let set = ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, 2e-17).unwrap();
            assert_eq!(set.operations()[0].translation[0], x.max(0.0));
        }
    }

    #[test]
    fn requires_representable_translations_even_when_the_rotation_cancels_them() {
        let mut ops = ordinary_c2();
        ops.operations[1].translation[0] = -0.1;
        assert!(matches!(
            ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, 1e-20),
            Err(MagneticOperationSetError::NormalizationLoss {
                operation_index: 1,
                component: 0,
                ..
            })
        ));
        let set = ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, 1e-8).unwrap();
        assert_eq!(set.operations()[1].translation[0], 0.9);
    }

    #[test]
    fn exact_translations_need_no_tolerance_floor() {
        let ops = x_translations(&[-2.5, f64::MAX]);
        let tolerance = f64::from_bits(1);
        let set = ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, tolerance).unwrap();
        assert_eq!(set.identity_index(), 1);
        assert_eq!(set.operations()[0].translation[0], 0.5);
        assert_eq!(set.operations()[1].translation[0], 0.0);
        assert_eq!(set.product_index(0, 0), Some(1));
    }

    #[test]
    fn resolves_product_errors_at_the_inclusive_tolerance_boundary() {
        // Rounding during reduction or composition can hide the residual of 2x + n*y.
        for (n, x, y, boundary) in [
            (3, 0.0, 1.0 / 3.0, f64::EPSILON / 4.0),
            (1_000_000_000, 0.0, 0.9, 1e8 * f64::EPSILON),
            (1 << 30, 1e-8, 0.5, 2e-8),
            (1 << 30, 0.0, -1e-17, f64::from(1 << 30) * 1e-17),
        ] {
            let mut ops = ordinary_c2();
            ops.operations[1].rotation = [[1, n, 0], [0, -1, 0], [0, 0, 1]];
            ops.operations[1].translation = [x, y, 0.0];
            assert!(matches!(
                ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, boundary.next_down()),
                Err(MagneticOperationSetError::MissingInverse { operation_index: 1 })
            ));
            let set = ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, boundary).unwrap();
            assert_eq!(set.product_index(1, 1), Some(0));
        }
    }

    #[test]
    fn distinguishes_ambiguity_from_a_rounded_duplicate() {
        let ops = x_translations(&[f64::from_bits(1), 0.875]);
        assert!(matches!(
            ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, 0.125),
            Err(MagneticOperationSetError::AmbiguousIdentity {
                first_index: 0,
                second_index: 1,
            })
        ));
        assert!(matches!(
            ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, 0.125_f64.next_up()),
            Err(MagneticOperationSetError::Duplicate { .. })
        ));
    }

    fn skew_reflections(x: f64, y: f64) -> SymmetryOps {
        let mut ops = x_translations(&[0.0, 0.5, x, x + 0.5]);
        for op in &mut ops.operations[2..] {
            op.rotation = [[1, 1 << 30, 0], [0, -1, 0], [0, 0, 1]];
            op.translation[1] = y;
        }
        ops
    }

    #[test]
    fn normalization_cannot_change_one_valid_table_into_another() {
        // Rounding y = -2^-56 to zero would turn the Klein four group into C4.
        let delta = 1.0 / f64::from(1 << 28);
        let ops = skew_reflections(0.125 + delta, -delta * delta);
        assert!(matches!(
            ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, 0.25),
            Err(MagneticOperationSetError::NormalizationLoss {
                operation_index: 2,
                component: 1,
                ..
            })
        ));
    }

    #[test]
    fn a_large_integer_part_cannot_hide_a_second_product_match() {
        let offset = 3.0 / f64::from(1 << 26);
        let ops = skew_reflections(0.125 - offset, 0.5);
        let tolerance = 0.25 + 2.0 * offset;
        assert!(matches!(
            ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, tolerance),
            Err(MagneticOperationSetError::AmbiguousProduct {
                left_index: 2,
                right_index: 2,
                first_index: 0,
                second_index: 1,
            })
        ));
        ValidatedMagneticOperationSet::try_from_symmetry_ops(&ops, tolerance.next_down()).unwrap();
    }

    #[test]
    fn rejects_ambiguous_products_modulo_the_lattice() {
        // Adding 9/16 to itself gives 1/8 modulo one, within the
        // tolerance of both 0 and 1/4 even though they are not duplicates.
        let operations = x_translations(&[0.0, 0.25, 9.0 / 16.0, 0.75]);
        assert!(matches!(
            ValidatedMagneticOperationSet::try_from_symmetry_ops(&operations, 0.13),
            Err(MagneticOperationSetError::AmbiguousProduct {
                left_index: 2,
                right_index: 2,
                first_index: 0,
                second_index: 1,
            })
        ));
    }

    #[test]
    fn rejects_two_distinct_identity_candidates() {
        let operations = x_translations(&[0.125, -0.125]);
        assert!(matches!(
            ValidatedMagneticOperationSet::try_from_symmetry_ops(&operations, 0.13),
            Err(MagneticOperationSetError::AmbiguousIdentity {
                first_index: 0,
                second_index: 1,
            })
        ));
    }

    #[test]
    fn checks_the_identity_on_the_right_as_well_as_the_left() {
        // W is an involution. W acting on the small y offset in e shifts
        // W*e by half a cell along x, while e*W still matches W.
        let mut operations = x_translations(&[0.0, 0.5, 0.0, 0.5]);
        operations.operations[0].translation[1] = 1.0 / 32.0;
        for op in &mut operations.operations[2..] {
            op.rotation = [[1, 16, 0], [0, -1, 0], [0, 0, 1]];
        }
        assert!(matches!(
            ValidatedMagneticOperationSet::try_from_symmetry_ops(&operations, 0.07),
            Err(MagneticOperationSetError::IdentityMismatch {
                identity_index: 0,
                operation_index: 2,
                left_product_index: 2,
                right_product_index: 3,
            })
        ));
    }

    #[test]
    fn requires_the_inverse_to_land_on_the_matched_identity() {
        // 13/32 + 23/32 is close to zero but matches 6/32, not 31/32.
        let operations = x_translations(&[31.0 / 32.0, 6.0 / 32.0, 13.0 / 32.0, 23.0 / 32.0]);
        assert!(matches!(
            ValidatedMagneticOperationSet::try_from_symmetry_ops(&operations, 0.13),
            Err(MagneticOperationSetError::MissingInverse { operation_index: 2 })
        ));

        // Separate one-sided inverses are insufficient: 1*2 = 3*1 = 0.
        let table = [
            vec![0, 1, 2, 3],
            vec![1, 1, 0, 2],
            vec![2, 3, 2, 0],
            vec![3, 0, 1, 3],
        ];
        assert!(matches!(
            validate_group_laws(&table, 0),
            Err(MagneticOperationSetError::MissingInverse { operation_index: 1 })
        ));
    }

    #[test]
    fn rejects_nonassociativity_even_when_the_first_generator_passes() {
        // The primed identity at index 1 associates with everything. For
        // a = 10/32 and b = 15/32, (a*a)*b = a but a*(a*b) = e.
        let translations = x_translations(&[0.0, 10.0 / 32.0, 15.0 / 32.0, 0.75]);
        let operations = SymmetryOps {
            operations: translations
                .iter()
                .flat_map(|&op| [op, op.with_kind(OperationKind::Antiunitary)])
                .collect(),
        };
        assert!(matches!(
            ValidatedMagneticOperationSet::try_from_symmetry_ops(&operations, 0.13),
            Err(MagneticOperationSetError::NotAssociative {
                left_index: 2,
                middle_index: 2,
                right_index: 4,
                left_product_index: 2,
                right_product_index: 0,
            })
        ));
    }

    #[test]
    fn preserves_inverse_and_closure_diagnostic_priority() {
        let operations = x_translations(&[0.0, 0.25]);
        assert!(matches!(
            ValidatedMagneticOperationSet::try_from_symmetry_ops(&operations, 1e-8),
            Err(MagneticOperationSetError::MissingInverse { operation_index: 1 })
        ));

        // Product (1, 1) is ambiguous, but (1, 4) is missing entirely.
        let mut operations = x_translations(&[0.0, 9.0 / 16.0, 0.25, 0.75]);
        operations.operations.push(ordinary_c2().operations[1]);
        assert!(matches!(
            ValidatedMagneticOperationSet::try_from_symmetry_ops(&operations, 0.13),
            Err(MagneticOperationSetError::NotClosed {
                left_index: 1,
                right_index: 4,
                ..
            })
        ));
    }

    #[test]
    fn reports_a_nonclosure_witness() {
        let c4 = SymmetryOp {
            rotation: [[0, -1, 0], [1, 0, 0], [0, 0, 1]],
            translation: [0.0; 3],
            time_reversal: false,
        };
        let c4_inverse = SymmetryOp {
            rotation: [[0, 1, 0], [-1, 0, 0], [0, 0, 1]],
            translation: [0.0; 3],
            time_reversal: false,
        };
        let operations = SymmetryOps {
            operations: vec![identity(false), c4, c4_inverse],
        };

        let error =
            ValidatedMagneticOperationSet::try_from_symmetry_ops(&operations, 1e-8).unwrap_err();
        assert!(matches!(
            error,
            MagneticOperationSetError::NotClosed {
                left_index: 1,
                right_index: 1,
                ..
            }
        ));
    }

    #[test]
    fn reports_large_rotation_products_without_panicking() {
        let shear = SymmetryOp {
            rotation: [[1, i32::MAX, 0], [0, 1, 0], [0, 0, 1]],
            translation: [0.0; 3],
            time_reversal: false,
        };
        let inverse_shear = SymmetryOp {
            rotation: [[1, -i32::MAX, 0], [0, 1, 0], [0, 0, 1]],
            translation: [0.0; 3],
            time_reversal: false,
        };
        let operations = SymmetryOps {
            operations: vec![identity(false), shear, inverse_shear],
        };

        assert!(matches!(
            ValidatedMagneticOperationSet::try_from_symmetry_ops(&operations, 1e-8),
            Err(MagneticOperationSetError::RotationProductOverflow {
                left_index: 1,
                right_index: 1,
                row: 0,
                column: 1,
            })
        ));
    }

    #[test]
    fn rejects_true_duplicates_but_distinguishes_time_reversal() {
        let mut translated_identity = identity(false);
        translated_identity.translation = [1.0, -2.0, 3.0];
        let duplicate = SymmetryOps {
            operations: vec![identity(false), translated_identity],
        };
        assert!(matches!(
            ValidatedMagneticOperationSet::try_from_symmetry_ops(&duplicate, 1e-8),
            Err(MagneticOperationSetError::Duplicate {
                first_index: 0,
                duplicate_index: 1
            })
        ));

        let grey_identity = SymmetryOps {
            operations: vec![identity(false), identity(true)],
        };
        ValidatedMagneticOperationSet::try_from_symmetry_ops(&grey_identity, 1e-8).unwrap();
    }

    #[test]
    fn identifies_a_known_group_lowered_from_cubic_structural_provenance() {
        let uni_number = 1005;
        let hall_number = crate::api::find_first_hall_for_uni(uni_number).unwrap();
        let operations =
            SymmetryOps::from_magnetic_database_with_hall(uni_number, hall_number).unwrap();
        let validated =
            ValidatedMagneticOperationSet::try_from_symmetry_ops(&operations, 1e-7).unwrap();
        let cubic_lattice = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

        let identification = validated.identify(&cubic_lattice, Some(517), 1e-5).unwrap();

        assert_eq!(identification.uni_number, uni_number);
        assert_eq!(identification.structural_supergroup_hall, Some(517));
        assert_eq!(identification.family_hall_number, hall_number);
        assert_eq!(identification.bns_number, "123.345");
    }

    #[test]
    fn axial_spin_lift_handles_identity_c2_and_inversion() {
        let identity = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let c2z = [[-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0]];
        let inversion = [[-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]];

        assert_quaternion_close(
            axial_spin_half_lift(&identity, 1e-12).unwrap(),
            [1.0, 0.0, 0.0, 0.0],
        );
        assert_quaternion_close(
            axial_spin_half_lift(&c2z, 1e-12).unwrap(),
            [0.0, 0.0, 0.0, 1.0],
        );
        assert_quaternion_close(
            axial_spin_half_lift(&inversion, 1e-12).unwrap(),
            [1.0, 0.0, 0.0, 0.0],
        );
    }

    #[test]
    fn axial_spin_lift_rejects_a_nonorthogonal_matrix() {
        let shear = [[1.0, 0.2, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        assert!(matches!(
            axial_spin_half_lift(&shear, 1e-8),
            Err(SpinLiftError::NotOrthogonal { .. })
        ));
    }
}
