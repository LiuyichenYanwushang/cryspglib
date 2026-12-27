//! Bridge connecting `SpaceGroup` (main spglib API) to the irrep module.
//!
//! Provides convenience methods on `SpaceGroup` for querying irreducible
//! representations, k-points, and character tables without manually
//! extracting the space group number.

use crate::SpaceGroup;
use crate::SymmetryOps;
use crate::irrep::labels::LabelConvention;
use crate::irrep::query;
use crate::irrep::query::{IsotropyEntry, MagneticIsotropyEntry};
use crate::irrep::types::IrrepRecord;
use crate::irrep::types::generated_data::SG_DATA_HALL;

/// Get H_ops in the final Hall setting used by PIR operation metadata.
///
/// For most SGs this matches the spglib default Hall setting.
/// This is suitable for operation mapping. Legacy [`IrrepRecord::characters`]
/// values may still refer to source Seitz representatives and must not be
/// paired with these operations as a phase-covariant character table.
pub fn canonical_hall_ops(sg: u8) -> Result<SymmetryOps, crate::SymError> {
    if sg == 0 || sg > 230 {
        return Err(crate::SymError::SpacegroupSearchFailed);
    }
    let hall = SG_DATA_HALL[sg as usize] as usize;
    if hall == 0 {
        // No canonical Hall recorded — fall back to SG-based lookup
        return SymmetryOps::from_sg(sg);
    }
    SymmetryOps::from_database(hall).or_else(|_| SymmetryOps::from_sg(sg))
}

impl SpaceGroup {
    // A dataset has public usize fields. Never truncate a malformed number
    // (e.g. 257) to another valid group when using the raw query API.
    fn irrep_query_number(&self) -> u8 {
        u8::try_from(self.spacegroup_number).unwrap_or(0)
    }

    /// All irreducible representations for this space group.
    pub fn irreps(&self) -> &'static [IrrepRecord] {
        query::irreps_of(self.irrep_query_number())
    }

    /// Unique k-points and their irrep indices under an explicit label
    /// convention, with both label spellings on every summary.
    ///
    /// CDML keeps the literal `"GM"` Γ symbol; BC reads the stored
    /// Bradley–Cracknell prefix (`"Γ"`) and skips records without a genuine BC
    /// label. The shared slice can be copied with `.to_vec()` when needed.
    pub fn kpoints(&self, convention: LabelConvention) -> &'static [query::KPointSummary] {
        query::kpoints_of(self.irrep_query_number(), convention)
    }

    /// Irreps at a k-point label under an explicit label convention.
    ///
    /// `label` is the k-point symbol: `"GM"` for CDML (matched literally,
    /// `"Γ"` is never accepted) and `"Γ"` or raw LaTeX for BC.
    pub fn irreps_at_k(
        &self,
        label: &str,
        convention: LabelConvention,
    ) -> Vec<&'static IrrepRecord> {
        query::irreps_at_k_label(self.irrep_query_number(), label, convention)
    }

    /// Irreps at specific k-point coordinates (fractional, common denominator).
    pub fn irreps_at_coords(&self, kx: i8, ky: i8, kz: i8, kd: i8) -> Vec<&'static IrrepRecord> {
        self.irreps()
            .iter()
            .filter(|r| r.kx == kx && r.ky == ky && r.kz == kz && r.kd == kd)
            .collect()
    }

    /// Formatted, operation-aware typed character table at the given k-point.
    ///
    /// Each family is built from its typed selected-arm view and columns are
    /// matched by complete Seitz operation, preserving complex character
    /// values. Typed-data failures are rendered as an explicit diagnostic.
    pub fn character_table(&self, kx: i8, ky: i8, kz: i8, kd: i8) -> String {
        query::format_character_table(self.irrep_query_number(), kx, ky, kz, kd)
    }

    /// Space group info — (Hermann-Mauguin symbol, Schoenflies symbol).
    pub fn sg_info(&self) -> Option<(&'static str, &'static str)> {
        query::sg_info(self.irrep_query_number())
    }

    /// All isotropy subgroups across all scalar irreps of this space group.
    ///
    /// Each entry includes the source irrep (k-point, label, dimension).
    pub fn isotropy_subgroups(&self) -> Vec<IsotropyEntry> {
        query::isotropy_subgroups_of(self.irrep_query_number())
    }

    /// All magnetic isotropy subgroups across all scalar irreps of this space group.
    pub fn magnetic_isotropy_subgroups(&self) -> Vec<MagneticIsotropyEntry> {
        query::magnetic_isotropy_subgroups_of(self.irrep_query_number())
    }

    /// Isotropy subgroups at a specific k-point for this space group.
    pub fn isotropy_at_k(&self, kx: i8, ky: i8, kz: i8, kd: i8) -> String {
        query::format_isotropy_table(self.irrep_query_number(), kx, ky, kz, kd)
    }

    /// Magnetic isotropy subgroups at a specific k-point for this space group.
    pub fn magnetic_isotropy_at_k(&self, kx: i8, ky: i8, kz: i8, kd: i8) -> String {
        query::format_magnetic_isotropy_table(self.irrep_query_number(), kx, ky, kz, kd)
    }

    /// Scalar irreps at a k-point label with their isotropy subgroups, under
    /// an explicit label convention.
    pub fn irreps_with_isotropy_at_k(
        &self,
        label: &str,
        convention: LabelConvention,
    ) -> Vec<(&'static IrrepRecord, String)> {
        self.irreps_at_k(label, convention)
            .into_iter()
            .filter(|ir| !ir.spinor)
            .map(|ir| {
                let subs = ir.subgroups();
                let desc = if subs.is_empty() {
                    "(none)".to_string()
                } else {
                    subs.iter()
                        .map(|s| format!("#{} {} dir={}", s.sg, s.symbol, s.direction))
                        .collect::<Vec<_>>()
                        .join("; ")
                };
                (ir, desc)
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn canonical_hall_ops_reports_invalid_space_group() {
        assert!(matches!(
            canonical_hall_ops(0),
            Err(crate::SymError::SpacegroupSearchFailed)
        ));
        assert!(matches!(
            canonical_hall_ops(231),
            Err(crate::SymError::SpacegroupSearchFailed)
        ));
        assert_eq!(canonical_hall_ops(221).unwrap().len(), 48);
    }
}
