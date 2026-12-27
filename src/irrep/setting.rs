//! Relate a **detected** standard setting to the irrep database.
//!
//! A space-group number alone does not determine an origin choice. This
//! module checks setting identity; it does not infer a change of origin,
//! prove that an external field preserves the group, or transform the input cell.
//!
//! ```
//! use cryspglib::{HallNumber, SpaceGroupNumber};
//! use cryspglib::irrep::setting::{DataHallError, DataHallSetting};
//! let sg = SpaceGroupNumber::new(48).unwrap();
//! let hall = |n| HallNumber::new(n).unwrap();
//! assert!(matches!(DataHallSetting::verify(sg, hall(228)),
//!     Err(DataHallError::Mismatch { required, .. }) if required == hall(229)));
//! let setting = DataHallSetting::verify(sg, hall(229))?;
//! assert_eq!(setting.operations()?.len(), 8);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

use crate::coordinates::{DataHall, KPoint, StandardCell};
use crate::irrep::LabelConvention;
use crate::irrep::query::{KPointSummary, data_hall_number, kpoints_of};
use crate::{HallNumber, InvalidIdentifier, SpaceGroup, SpaceGroupNumber, SymError, SymmetryOps};

/// Why a detected setting cannot be used as an irrep setting.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
pub enum DataHallError {
    /// A public dataset field is outside its identifier domain.
    #[error(transparent)]
    InvalidIdentifier(#[from] InvalidIdentifier),
    /// No valid data Hall was recorded. Never substitute the first setting.
    #[error("no irrep setting for space group {group}")]
    Missing { group: SpaceGroupNumber },
    /// These Hall settings are not interchangeable even for the same space group.
    #[error("space group {group}: detected Hall {detected}, irrep data require Hall {required}")]
    Mismatch {
        group: SpaceGroupNumber,
        detected: HallNumber,
        required: HallNumber,
    },
}

/// Evidence of agreement between a given pair of identifiers and the catalogue.
/// This immutable snapshot certifies only those identifiers, not an arbitrary
/// mutable dataset, atom ordering, operation order, or the provenance of a vector.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DataHallSetting {
    group: SpaceGroupNumber,
    hall: HallNumber,
}

impl DataHallSetting {
    /// Require an exact match with the setting recorded in the irrep data.
    pub fn verify(group: SpaceGroupNumber, detected: HallNumber) -> Result<Self, DataHallError> {
        let required = data_hall_number(group).ok_or(DataHallError::Missing { group })?;
        if detected != required {
            return Err(DataHallError::Mismatch {
                group,
                detected,
                required,
            });
        }
        Ok(Self {
            group,
            hall: required,
        })
    }

    /// The verified international space-group number.
    pub const fn group(self) -> SpaceGroupNumber {
        self.group
    }

    /// The verified Hall number, not necessarily the first setting.
    pub const fn hall(self) -> HallNumber {
        self.hall
    }

    /// All database representatives. These are **not** character-table columns.
    pub fn operations(self) -> Result<SymmetryOps, SymError> {
        SymmetryOps::from_hall_number(self.hall)
    }

    /// The same shared point catalogue as the free query with this group number.
    pub fn kpoints(self, convention: LabelConvention) -> &'static [KPointSummary] {
        kpoints_of(self.group.get() as u8, convention)
    }

    /// Reinterpret a reciprocal vector in this data setting as standard-cell
    /// coordinates. No basis change is needed because the settings agree.
    /// To reach the input cell use [`crate::coordinates::Transform::pullback_k`].
    pub const fn to_standard_k(self, k: KPoint<DataHall>) -> KPoint<StandardCell> {
        k.in_standard()
    }
}

impl SpaceGroup {
    /// Check both raw identifiers without narrowing out-of-range dataset fields.
    pub fn data_hall_setting(&self) -> Result<DataHallSetting, DataHallError> {
        DataHallSetting::verify(
            SpaceGroupNumber::try_from(self.spacegroup_number)?,
            HallNumber::try_from(self.hall_number)?,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Crystal;

    #[test]
    fn catalogue_round_trip_and_wrong_settings() {
        for n in 1..=230 {
            let group = SpaceGroupNumber::new(n).unwrap();
            let hall = data_hall_number(group).unwrap();
            let verified = DataHallSetting::verify(group, hall).unwrap();
            assert_eq!(verified.group(), group);
            assert_eq!(verified.hall(), hall);
            assert!(std::ptr::eq(
                verified.kpoints(LabelConvention::Cdml),
                kpoints_of(n, LabelConvention::Cdml)
            ));
            let other = HallNumber::new(if hall.get() == 1 { 2 } else { 1 }).unwrap();
            assert_eq!(
                DataHallSetting::verify(group, other),
                Err(DataHallError::Mismatch {
                    group,
                    detected: other,
                    required: hall
                })
            );
        }
    }

    #[test]
    fn dataset_identifiers_do_not_truncate_and_frames_round_trip() {
        let crystal = Crystal::new(
            [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
            vec![[0.; 3]],
            vec![1],
        )
        .unwrap();
        let mut data = crystal.analyze().dataset().unwrap();
        let setting = data.data_hall_setting().unwrap();
        let q = KPoint::<DataHall>::try_new([0.5, 0.25, 0.]).unwrap();
        let std_k = setting.to_standard_k(q);
        assert_eq!(std_k.components(), q.components());
        let k = data.input_to_standard().unwrap().pullback_k(std_k).unwrap();
        assert_eq!(k.components(), q.components());
        data.spacegroup_number += 256;
        assert!(matches!(
            data.data_hall_setting(),
            Err(DataHallError::InvalidIdentifier(_))
        ));
        data.spacegroup_number = setting.group().get();
        data.hall_number += 65536;
        assert!(matches!(
            data.data_hall_setting(),
            Err(DataHallError::InvalidIdentifier(_))
        ));
    }
}
