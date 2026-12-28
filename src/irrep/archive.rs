//! Physical and complex archive numbers are different domains. Neither is a
//! zero-based [`IrrepId`](super::types::IrrepId) in the generated query table.
//!
//! ```compile_fail,E0308
//! use cryspglib::irrep::archive::{PirNumber, CirNumber};
//! let physical = PirNumber::new(29).unwrap();
//! let _: CirNumber = physical;
//! ```

use std::num::NonZeroU16;

macro_rules! archive_number {
    ($name:ident, $last:literal, $doc:literal) => {
        #[doc = $doc]
        #[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
        #[repr(transparent)]
        pub struct $name(NonZeroU16);

        impl $name {
            pub const MAX: u32 = $last;

            pub const fn new(value: u32) -> Option<Self> {
                if value > Self::MAX {
                    return None;
                }
                match NonZeroU16::new(value as u16) {
                    Some(n) => Some(Self(n)),
                    None => None,
                }
            }

            pub const fn get(self) -> u32 {
                self.0.get() as u32
            }
        }
    };
}

archive_number!(
    PirNumber,
    10_294,
    "One-based source number in the physical PIR archive."
);
archive_number!(
    CirNumber,
    11_202,
    "One-based source number in the complex CIR archive."
);

impl super::types::CompoundConstituentCharacter {
    /// Check the number carried by an editable export; this is not an ownership proof.
    pub fn cir_number(&self) -> Option<CirNumber> {
        CirNumber::new(self.irnumber)
    }
}
