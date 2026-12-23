//! Coplanar non-collinear spin-space point groups (NSSPG/SSPG), point-group layer.
//!
//! This module treats a coplanar spin-space group only through its finite spin
//! part point group: spatial translations, spin translations and spatial
//! rotations are projected out.  A representation is the pair of standard
//! Hermann--Mauguin symbols `(NSSPG, SSPG)`, where `SSPG` is the full spin
//! point group and `NSSPG` is its proper subgroup (the nontrivial spin-space
//! point group).  For coplanar non-collinear order the spin-only group is
//! `{E, m_normal}`, so `SSPG = NSSPG x {E, m_normal}`.
//!
//! The pinned table contains the 48 distinct coplanar `SSPG` symbols found in
//! the FindSpinGroup public database release (and the 47 distinct `NSSPG`
//! symbols; `NSSPG = 2` occurs for both `2/m` and `mm2`).  It is generated from
//! one verified representative export per `SSPG` symbol by
//! `scripts/generate_ssg_coplanar_point_group_data.py`.
//!
//! The canonical action group of a record lives in the moment plane: a cyclic
//! group `C_n` for the `C_nh` family and a dihedral group `D_n` for the
//! `D_nh`/`C2v` family.  A unitary operation with planar action `A` lifts to
//! the proper 3x3 spin matrix `block_diag(A, det A)`; its anti-unitary partner
//! (the spin-only mirror partner) supplies the improper lift.  Consequently the
//! 2x2 unitary action group alone determines `(NSSPG, SSPG)`.

use super::SpinAction;
use super::coplanar::{CoplanarAction, CoplanarSpinGroup};
use super::database::ssg_coplanar_point_group_data as data;

/// Default action tolerance used when the detected group's `direction` tolerance is zero.
pub const DEFAULT_COPLANAR_POINT_GROUP_TOLERANCE: f64 = 1e-8;

/// Largest accepted action tolerance for coplanar point-group identification.
///
/// The smallest angular separation in the pinned table is `2*pi/48`; `1e-2`
/// stays far below that while absorbing floating-point noise.
pub const MAX_COPLANAR_POINT_GROUP_TOLERANCE: f64 = 1e-2;

/// Canonical 1-based index of a pinned coplanar spin-space point-group record.
///
/// The international label of a point group is its Hermann--Mauguin symbol
/// pair (`NSSPG`, `SSPG`); this number is the stable canonical table order
/// (ascending rotation order, cyclic before dihedral).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct CoplanarSpinPointGroupNumber(u16);

impl CoplanarSpinPointGroupNumber {
    /// Construct from a 1-based canonical table index.
    pub fn new(number: u16) -> Option<Self> {
        if number != 0 && usize::from(number) <= data::RECORD_COUNT {
            Some(Self(number))
        } else {
            None
        }
    }

    /// The 1-based canonical table index.
    pub const fn index(self) -> u16 {
        self.0
    }

    pub(crate) const fn from_parts_unchecked(number: u16) -> Self {
        Self(number)
    }
}

impl core::fmt::Display for CoplanarSpinPointGroupNumber {
    fn fmt(&self, formatter: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(formatter, "{}", self.0)
    }
}

/// One pinned coplanar non-collinear spin-space point-group record.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CoplanarSpinPointGroupRecord {
    /// Canonical 1-based table number.
    pub number: CoplanarSpinPointGroupNumber,
    /// Nontrivial spin-space point group (proper spin rotations) HM symbol.
    pub nsspg: &'static str,
    /// Full spin-space point group (`NSSPG x {E, m}`) HM symbol.
    pub sspg: &'static str,
    /// Order `n` of the rotation subgroup of the planar action group.
    pub rotation_order: u16,
    /// Whether the planar action group is dihedral (`D_n`) rather than cyclic (`C_n`).
    pub dihedral: bool,
    /// Order of the proper spin point group `NSSPG`.
    pub nsspg_order: u16,
    /// Order of the full spin point group `SSPG`.
    pub sspg_order: u16,
    /// FindSpinGroup full-SSG identifier of the pinned representative export.
    pub representative_identifier: &'static str,
}

impl CoplanarSpinPointGroupRecord {
    /// Canonical planar `O(2)` action group of the unitary (proper) operations.
    ///
    /// For `dihedral = false` this is the cyclic group `C_n` of rotations;
    /// for `dihedral = true` it is the dihedral group `D_n` containing `n`
    /// rotations and `n` reflections.  The length is `nsspg_order`.
    pub fn canonical_actions(&self) -> Vec<CoplanarAction> {
        let n = self.rotation_order as usize;
        let mut actions = Vec::with_capacity(self.nsspg_order as usize);
        for k in 0..n {
            let angle = 2.0 * core::f64::consts::PI * (k as f64) / (n as f64);
            let (sin, cos) = angle.sin_cos();
            actions.push(CoplanarAction::from_matrix([[cos, -sin], [sin, cos]]));
            if self.dihedral {
                // Rotation composed with reflection across the x axis.
                actions.push(CoplanarAction::from_matrix([[cos, sin], [sin, -cos]]));
            }
        }
        actions
    }

    /// Canonical 3x3 spin matrices of the proper subgroup `NSSPG`.
    pub fn canonical_nsspg_matrices(&self) -> Vec<[[f64; 3]; 3]> {
        let mut matrices = Vec::with_capacity(self.nsspg_order as usize);
        for action in self.canonical_actions() {
            let matrix = action.matrix();
            let normal = if action.determinant() > 0.0 {
                1.0
            } else {
                -1.0
            };
            matrices.push([
                [matrix[0][0], matrix[0][1], 0.0],
                [matrix[1][0], matrix[1][1], 0.0],
                [0.0, 0.0, normal],
            ]);
        }
        matrices
    }

    /// Canonical 3x3 spin matrices of the full spin point group `SSPG`.
    pub fn canonical_sspg_matrices(&self) -> Vec<[[f64; 3]; 3]> {
        let mut matrices = Vec::with_capacity(self.sspg_order as usize);
        for action in self.canonical_actions() {
            let matrix = action.matrix();
            let normal = if action.determinant() > 0.0 {
                1.0
            } else {
                -1.0
            };
            matrices.push([
                [matrix[0][0], matrix[0][1], 0.0],
                [matrix[1][0], matrix[1][1], 0.0],
                [0.0, 0.0, normal],
            ]);
            matrices.push([
                [matrix[0][0], matrix[0][1], 0.0],
                [matrix[1][0], matrix[1][1], 0.0],
                [0.0, 0.0, -normal],
            ]);
        }
        matrices
    }
}

/// All pinned coplanar point-group records in canonical order.
pub fn coplanar_spin_point_groups()
-> impl ExactSizeIterator<Item = &'static CoplanarSpinPointGroupRecord> {
    data::RECORDS.iter()
}

/// Look up one record by its canonical table number.
pub fn coplanar_spin_point_group(
    number: CoplanarSpinPointGroupNumber,
) -> Option<&'static CoplanarSpinPointGroupRecord> {
    data::RECORDS
        .binary_search_by_key(&number, |record| record.number)
        .ok()
        .map(|index| &data::RECORDS[index])
}

/// Look up one record by its standard `(NSSPG, SSPG)` Hermann--Mauguin symbols.
pub fn coplanar_spin_point_group_by_symbols(
    nsspg: &str,
    sspg: &str,
) -> Option<&'static CoplanarSpinPointGroupRecord> {
    data::RECORDS
        .iter()
        .find(|record| record.nsspg == nsspg && record.sspg == sspg)
}

/// Look up one record by its full `SSPG` Hermann--Mauguin symbol (unique).
pub fn coplanar_spin_point_group_by_sspg(
    sspg: &str,
) -> Option<&'static CoplanarSpinPointGroupRecord> {
    data::RECORDS.iter().find(|record| record.sspg == sspg)
}

/// Number of pinned coplanar point-group records (48 in the current release).
pub const fn coplanar_spin_point_group_count() -> usize {
    data::RECORD_COUNT
}

/// Database release id pinned by the generated table.
pub const fn coplanar_spin_point_group_release_id() -> u32 {
    data::RELEASE_ID
}

/// Database release name pinned by the generated table.
pub const fn coplanar_spin_point_group_release_name() -> &'static str {
    data::RELEASE_NAME
}

/// SHA-256 of the database release's indexed source file.
pub const fn coplanar_spin_point_group_source_sha256() -> &'static str {
    data::SOURCE_SHA256
}

/// SHA-256 of the verified representative-export manifest consumed by the generator.
pub const fn coplanar_spin_point_group_manifest_sha256() -> &'static str {
    data::MANIFEST_SHA256
}

/// Failure modes of coplanar spin-space point-group identification.
#[derive(Debug, Clone, thiserror::Error)]
pub enum CoplanarSpinPointGroupIdentificationError {
    /// The detected group has no unitary operation.
    #[error("cannot identify an empty coplanar spin group")]
    EmptyGroup,
    /// The requested action tolerance is not a finite value in
    /// `(0, MAX_COPLANAR_POINT_GROUP_TOLERANCE]`.
    #[error("invalid coplanar point-group identification tolerance {tolerance}")]
    InvalidTolerance { tolerance: f64 },
    /// A unitary action matrix contains a non-finite entry.
    #[error("coplanar action of operation {operation_index} is not finite")]
    NonFiniteAction { operation_index: usize },
    /// The projected unitary actions do not form a finite cyclic or dihedral
    /// subgroup of `O(2)`.
    #[error(
        "coplanar action group has {rotations} proper and {reflections} improper actions; \
         expected a finite cyclic or dihedral subgroup of O(2)"
    )]
    InconsistentActionGroup {
        rotations: usize,
        reflections: usize,
    },
    /// No pinned record has this rotation order and cyclic/dihedral family.
    #[error(
        "no pinned coplanar spin-space point group matches rotation order {rotation_order} \
         (dihedral={dihedral})"
    )]
    NoPinnedPointGroup {
        rotation_order: usize,
        dihedral: bool,
    },
}

/// Result of a successful coplanar spin-space point-group identification.
#[derive(Debug, Clone, Copy)]
pub struct CoplanarSpinPointGroupIdentification {
    /// Canonical table number.
    pub number: CoplanarSpinPointGroupNumber,
    /// Pinned point-group record.
    pub record: &'static CoplanarSpinPointGroupRecord,
}

impl CoplanarSpinPointGroupIdentification {
    /// Standard NSSPG Hermann--Mauguin symbol.
    pub fn nsspg(self) -> &'static str {
        self.record.nsspg
    }

    /// Standard SSPG Hermann--Mauguin symbol.
    pub fn sspg(self) -> &'static str {
        self.record.sspg
    }
}

fn validate_tolerance(tolerance: f64) -> Result<(), CoplanarSpinPointGroupIdentificationError> {
    if !tolerance.is_finite() || tolerance <= 0.0 || tolerance > MAX_COPLANAR_POINT_GROUP_TOLERANCE
    {
        return Err(CoplanarSpinPointGroupIdentificationError::InvalidTolerance { tolerance });
    }
    Ok(())
}

fn identify_action_set(
    actions: &[CoplanarAction],
    tolerance: f64,
) -> Result<&'static CoplanarSpinPointGroupRecord, CoplanarSpinPointGroupIdentificationError> {
    validate_tolerance(tolerance)?;
    let mut unique: Vec<CoplanarAction> = Vec::new();
    for (operation_index, &action) in actions.iter().enumerate() {
        if action
            .matrix()
            .iter()
            .flatten()
            .any(|value| !value.is_finite())
        {
            return Err(CoplanarSpinPointGroupIdentificationError::NonFiniteAction {
                operation_index,
            });
        }
        if !unique
            .iter()
            .any(|existing| existing.residual(action) <= tolerance)
        {
            unique.push(action);
        }
    }
    if unique.is_empty()
        || !unique
            .iter()
            .any(|action| action.residual(CoplanarAction::IDENTITY) <= tolerance)
    {
        return Err(
            CoplanarSpinPointGroupIdentificationError::InconsistentActionGroup {
                rotations: 0,
                reflections: 0,
            },
        );
    }
    let mut rotations = 0usize;
    let mut reflections = 0usize;
    for action in &unique {
        let determinant = action.determinant();
        if !determinant.is_finite() {
            return Err(
                CoplanarSpinPointGroupIdentificationError::InconsistentActionGroup {
                    rotations,
                    reflections,
                },
            );
        }
        if determinant > 0.0 {
            rotations += 1;
        } else if determinant < 0.0 {
            reflections += 1;
        } else {
            return Err(
                CoplanarSpinPointGroupIdentificationError::InconsistentActionGroup {
                    rotations,
                    reflections,
                },
            );
        }
    }
    let (rotation_order, dihedral) = if reflections == 0 {
        (rotations, false)
    } else if reflections == rotations {
        (rotations, true)
    } else {
        return Err(
            CoplanarSpinPointGroupIdentificationError::InconsistentActionGroup {
                rotations,
                reflections,
            },
        );
    };
    let Ok(rotation_order) = u16::try_from(rotation_order) else {
        return Err(
            CoplanarSpinPointGroupIdentificationError::NoPinnedPointGroup {
                rotation_order,
                dihedral,
            },
        );
    };
    data::RECORDS
        .iter()
        .find(|record| record.rotation_order == rotation_order && record.dihedral == dihedral)
        .ok_or(
            CoplanarSpinPointGroupIdentificationError::NoPinnedPointGroup {
                rotation_order: rotation_order as usize,
                dihedral,
            },
        )
}

/// Identify the coplanar non-collinear spin-space point group of a detected
/// [`CoplanarSpinGroup`], ignoring spatial translations, spin translations and
/// spatial rotations.
///
/// Only the distinct 2x2 `O(2)` actions of the unitary operations enter the
/// point-group signature.  The action tolerance is the detected group's
/// `SpinTolerances::direction` and must lie in `(0, MAX_COPLANAR_POINT_GROUP_TOLERANCE]`.
pub fn identify_coplanar_spin_point_group(
    group: &CoplanarSpinGroup,
) -> Result<CoplanarSpinPointGroupIdentification, CoplanarSpinPointGroupIdentificationError> {
    let direction = group.tolerances().direction;
    let tolerance = if direction == 0.0 {
        DEFAULT_COPLANAR_POINT_GROUP_TOLERANCE
    } else {
        direction
    };
    identify_coplanar_spin_point_group_with_tolerance(group, tolerance)
}

/// Identify a coplanar spin-space point group using an explicit action tolerance.
pub fn identify_coplanar_spin_point_group_with_tolerance(
    group: &CoplanarSpinGroup,
    tolerance: f64,
) -> Result<CoplanarSpinPointGroupIdentification, CoplanarSpinPointGroupIdentificationError> {
    validate_tolerance(tolerance)?;
    let actions: Vec<CoplanarAction> = group
        .operations()
        .iter()
        .filter(|operation| operation.kind.is_unitary())
        .map(|operation| operation.action)
        .collect();
    if actions.is_empty() {
        return Err(CoplanarSpinPointGroupIdentificationError::EmptyGroup);
    }
    let record = identify_action_set(&actions, tolerance)?;
    Ok(CoplanarSpinPointGroupIdentification {
        number: record.number,
        record,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Crystal;
    use crate::spin_group::{SpinTolerances, detect_coplanar_spin_group};

    fn action_product(left: CoplanarAction, right: CoplanarAction) -> CoplanarAction {
        left.compose(right)
    }

    fn assert_action_closure(actions: &[CoplanarAction]) {
        for &left in actions {
            for &right in actions {
                let product = action_product(left, right);
                assert!(
                    actions
                        .iter()
                        .any(|candidate| candidate.residual(product) < 1e-9),
                    "product missing from canonical action group"
                );
            }
        }
    }

    #[test]
    fn pinned_point_group_table_is_consistent() {
        assert_eq!(coplanar_spin_point_group_count(), 48);
        assert_eq!(coplanar_spin_point_group_release_id(), 2);
        assert_eq!(
            coplanar_spin_point_group_release_name(),
            "local-mysql8-output"
        );
        assert_eq!(
            coplanar_spin_point_group_source_sha256(),
            "fcb74e809a9153e73e245c8b7dd63016d32da8589ec8588fb3266bcf09824505"
        );
        assert_eq!(coplanar_spin_point_group_manifest_sha256().len(), 64);
        let mut orders = std::collections::BTreeSet::new();
        let mut numbers = Vec::new();
        let mut sspg_symbols = std::collections::BTreeSet::new();
        let mut nsspg_symbols = std::collections::BTreeSet::new();
        for record in coplanar_spin_point_groups() {
            numbers.push(record.number.index());
            assert!(sspg_symbols.insert(record.sspg));
            nsspg_symbols.insert(record.nsspg);
            orders.insert(record.rotation_order);
            let expected_nsspg_order = if record.dihedral {
                2 * record.rotation_order
            } else {
                record.rotation_order
            };
            assert_eq!(record.nsspg_order, expected_nsspg_order);
            assert_eq!(record.sspg_order, 2 * record.nsspg_order);
            assert_eq!(
                coplanar_spin_point_group(record.number).map(|found| found.sspg),
                Some(record.sspg)
            );
            assert_eq!(
                coplanar_spin_point_group_by_symbols(record.nsspg, record.sspg)
                    .map(|found| found.number),
                Some(record.number)
            );
            assert_eq!(
                coplanar_spin_point_group_by_sspg(record.sspg).map(|found| found.number),
                Some(record.number)
            );
        }
        assert_eq!(numbers, (1..=48).collect::<Vec<_>>());
        assert_eq!(sspg_symbols.len(), 48);
        assert_eq!(nsspg_symbols.len(), 47);
        assert_eq!(orders.len(), 24);
        assert!(coplanar_spin_point_group_by_symbols("2", "2/m").is_some());
        assert!(coplanar_spin_point_group_by_symbols("2", "mm2").is_some());
        assert!(coplanar_spin_point_group_by_sspg("missing").is_none());
        assert!(CoplanarSpinPointGroupNumber::new(0).is_none());
        assert!(CoplanarSpinPointGroupNumber::new(49).is_none());
    }

    #[test]
    fn canonical_point_group_groups_have_expected_orders_and_closure() {
        for record in coplanar_spin_point_groups() {
            let actions = record.canonical_actions();
            assert_eq!(actions.len(), record.nsspg_order as usize);
            assert_action_closure(&actions);
            let proper = record.canonical_nsspg_matrices();
            assert_eq!(proper.len(), record.nsspg_order as usize);
            for matrix in &proper {
                assert!(determinant3(*matrix) > 0.999);
            }
            let full = record.canonical_sspg_matrices();
            assert_eq!(full.len(), record.sspg_order as usize);
            let improper = full
                .iter()
                .filter(|matrix| determinant3(**matrix) < 0.0)
                .count();
            assert_eq!(improper, record.nsspg_order as usize);
        }
    }

    fn determinant3(matrix: [[f64; 3]; 3]) -> f64 {
        matrix[0][0] * (matrix[1][1] * matrix[2][2] - matrix[1][2] * matrix[2][1])
            - matrix[0][1] * (matrix[1][0] * matrix[2][2] - matrix[1][2] * matrix[2][0])
            + matrix[0][2] * (matrix[1][0] * matrix[2][1] - matrix[1][1] * matrix[2][0])
    }

    #[test]
    fn every_pinned_point_group_self_identifies() {
        for record in coplanar_spin_point_groups() {
            let actions = record.canonical_actions();
            let identified = identify_action_set(&actions, 1e-9).unwrap();
            assert_eq!(identified.number, record.number);
            assert_eq!(identified.nsspg, record.nsspg);
            assert_eq!(identified.sspg, record.sspg);
        }
    }

    #[test]
    fn unknown_or_inconsistent_action_sets_are_rejected() {
        let allowed = 11usize;
        let rotations = (0..allowed)
            .map(|k| {
                let angle = 2.0 * core::f64::consts::PI * (k as f64) / (allowed as f64);
                let (sin, cos) = angle.sin_cos();
                CoplanarAction::from_matrix([[cos, -sin], [sin, cos]])
            })
            .collect::<Vec<_>>();
        assert!(matches!(
            identify_action_set(&rotations, 1e-9),
            Err(
                CoplanarSpinPointGroupIdentificationError::NoPinnedPointGroup {
                    rotation_order: 11,
                    dihedral: false
                }
            )
        ));
        let inconsistent = [
            CoplanarAction::IDENTITY,
            CoplanarAction::from_matrix([[1.0, 0.0], [0.0, -1.0]]),
            CoplanarAction::from_matrix([[-1.0, 0.0], [0.0, -1.0]]),
        ];
        assert!(matches!(
            identify_action_set(&inconsistent, 1e-9),
            Err(
                CoplanarSpinPointGroupIdentificationError::InconsistentActionGroup {
                    rotations: 2,
                    reflections: 1
                }
            )
        ));
        assert!(matches!(
            identify_action_set(&rotations, 0.0),
            Err(CoplanarSpinPointGroupIdentificationError::InvalidTolerance { .. })
        ));
        assert!(matches!(
            identify_action_set(&rotations, 1e-2 * 2.0),
            Err(CoplanarSpinPointGroupIdentificationError::InvalidTolerance { .. })
        ));
    }

    #[test]
    fn detect_then_identify_coplanar_point_group() {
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
        let moments = angles.map(|angle| [angle.cos(), angle.sin(), 0.0]);
        let group =
            detect_coplanar_spin_group(&crystal, &moments, SpinTolerances::default()).unwrap();
        let identified = identify_coplanar_spin_point_group(&group).unwrap();
        assert_eq!(identified.nsspg(), "32");
        assert_eq!(identified.sspg(), "-62m");
        assert_eq!(identified.record.rotation_order, 3);
        assert!(identified.record.dihedral);
    }
}
