//! Exact Seitz representatives in database order, including centering copies.

use crate::mathfunc::{Mat3I, Vec3};
use crate::msg_database::{
    MAGNETIC_SPACEGROUP_OPERATION_INDEX, MAGNETIC_SPACEGROUP_UNI_MAPPING,
    MAGNETIC_SYMMETRY_OPERATIONS,
};
use crate::spg_database::{
    LAYER_SYMMETRY_OPERATION_INDEX, SYMMETRY_OPERATION_INDEX, SYMMETRY_OPERATIONS,
};
use crate::{HallNumber, LayerHallNumber, OperationKind, SymmetryOp, UniNumber};

/// Denominator of the three translation digits in a database operation.
pub const TRANSLATION_DENOMINATOR: i32 = 12;
const ROTATION_RADIX: i32 = 3_i32.pow(9);
const TIME_REVERSAL_RADIX: i32 = ROTATION_RADIX * TRANSLATION_DENOMINATOR.pow(3);

/// A compatible UNI and Hall pair, not a claim about a detected input frame.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct UniHall {
    uni: UniNumber,
    hall: HallNumber,
}

impl UniNumber {
    fn hall_indices(self) -> std::ops::Range<usize> {
        let [count, first] = MAGNETIC_SPACEGROUP_UNI_MAPPING[self.get()];
        first as usize..(first + count) as usize
    }

    /// All settings of this magnetic group in database order.
    pub fn settings(self) -> impl ExactSizeIterator<Item = UniHall> + DoubleEndedIterator {
        self.hall_indices().map(move |index| UniHall {
            uni: self,
            hall: HallNumber::try_from(index).expect("valid Hall in the UNI mapping"),
        })
    }

    /// The default setting used by magnetic database queries without an explicit Hall.
    pub fn first_setting(self) -> UniHall {
        self.settings().next().expect("every UNI has a setting")
    }
}

impl UniHall {
    /// Reject individually valid identifiers that do not name a joint setting.
    pub fn new(uni: UniNumber, hall: HallNumber) -> Option<Self> {
        uni.hall_indices()
            .contains(&hall.get())
            .then_some(Self { uni, hall })
    }

    pub const fn uni(self) -> UniNumber {
        self.uni
    }

    pub const fn hall(self) -> HallNumber {
        self.hall
    }

    pub(crate) fn offset(self) -> usize {
        self.hall.get() - self.uni.hall_indices().start
    }

    /// Magnetic representatives, without reordering by unitary character.
    pub fn operations(
        self,
    ) -> impl ExactSizeIterator<Item = DatabaseOperation<Self>> + DoubleEndedIterator {
        operations(
            self,
            MAGNETIC_SPACEGROUP_OPERATION_INDEX[self.uni.get()][self.offset()],
            &MAGNETIC_SYMMETRY_OPERATIONS,
        )
    }
}

impl HallNumber {
    /// Ordinary representatives in this Hall setting, not necessarily the irrep data setting.
    pub fn operations(
        self,
    ) -> impl ExactSizeIterator<Item = DatabaseOperation<Self>> + DoubleEndedIterator {
        operations(
            self,
            SYMMETRY_OPERATION_INDEX[self.get()],
            &SYMMETRY_OPERATIONS,
        )
    }
}

impl LayerHallNumber {
    /// Layer representatives with the conventional nonperiodic axis Z.
    pub fn operations(
        self,
    ) -> impl ExactSizeIterator<Item = DatabaseOperation<Self>> + DoubleEndedIterator {
        operations(
            self,
            LAYER_SYMMETRY_OPERATION_INDEX[self.get()],
            &SYMMETRY_OPERATIONS,
        )
    }
}

/// A representative bound to the setting from which it was read.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct DatabaseOperation<S> {
    setting: S,
    encoded: i32,
}

fn operations<S: Copy>(
    setting: S,
    [count, start]: [i32; 2],
    table: &'static [i32],
) -> impl ExactSizeIterator<Item = DatabaseOperation<S>> + DoubleEndedIterator {
    table[start as usize..(start + count) as usize]
        .iter()
        .map(move |&encoded| DatabaseOperation { setting, encoded })
}

impl<S: Copy> DatabaseOperation<S> {
    pub const fn setting(self) -> S {
        self.setting
    }

    pub fn rotation(self) -> Mat3I {
        decode_rotation(self.encoded)
    }

    /// Unreduced numerators over [`TRANSLATION_DENOMINATOR`], decoded without rounding.
    pub fn translation_numerator(self) -> [i32; 3] {
        decode_translation(self.encoded)
    }

    pub const fn kind(self) -> OperationKind {
        OperationKind::from_time_reversal(self.encoded / TIME_REVERSAL_RADIX != 0)
    }

    pub fn translation_f64(self) -> Vec3 {
        translation_f64(self.translation_numerator())
    }

    /// Materialize a numerical operation without its database setting.
    pub fn to_symmetry_op(self) -> SymmetryOp {
        SymmetryOp::new(self.rotation(), self.translation_f64(), self.kind())
    }
}

pub(crate) fn decode_rotation(mut encoded: i32) -> Mat3I {
    let mut rotation = [[0; 3]; 3];
    for entry in rotation.iter_mut().flatten().rev() {
        *entry = encoded % 3 - 1;
        encoded /= 3;
    }
    rotation
}

pub(crate) fn decode_translation(encoded: i32) -> [i32; 3] {
    let t = encoded / ROTATION_RADIX;
    let d = TRANSLATION_DENOMINATOR;
    [t / (d * d) % d, t / d % d, t % d]
}

pub(crate) fn translation_f64(numerator: [i32; 3]) -> Vec3 {
    numerator.map(|n| f64::from(n) / f64::from(TRANSLATION_DENOMINATOR))
}
