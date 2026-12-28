//! Read-only irrep queries in the database Hall setting.

use std::{fmt, iter};

use crate::coordinates::{DataHall, FrameError, InputCell, KPoint};
use crate::{SpaceGroup, SpaceGroupNumber};

use super::isotropy::{
    IsotropyDirection, IsotropyError, IsotropyId, IsotropySubgroup, isotropy_subgroup_for_direction,
};
use super::labels::{IrrepLabels, LabelConvention, normalize_bc_label};
use super::query::{self, CharacterTable, CharacterTableError, KPointSummary};
use super::setting::{DataHallError, DataHallSetting};
use super::subduction::star::decompose::{
    FullStarError, FullStarSubduction, subduce_full_star_with_embedding,
};
use super::subduction::{SubductionError, SubgroupEmbedding};
use super::types::{IrrepRecord, KVector};

/// One space group and one label convention. BC never substitutes CDML labels.
///
/// ```
/// use cryspglib::SpaceGroupNumber;
/// use cryspglib::irrep::{CatalogError, LabelConvention::Cdml, isotropy::IsotropyDirection};
///
/// let catalog = SpaceGroupNumber::new(221).unwrap().catalog(Cdml);
/// let x = catalog.point("X")?;
/// assert_eq!(x.character_table()?.rows().len(), x.records().len());
/// let bound = catalog.embedding("GM4+", IsotropyDirection::Label("P1"))?;
/// let report = bound.subduce_full_star("X1+")?;
/// assert_eq!((report.subgroup_sg(), report.blocks().len()), (83, 2));
/// # Ok::<(), CatalogError>(())
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Catalog {
    group: SpaceGroupNumber,
    convention: LabelConvention,
}

impl fmt::Display for Catalog {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "SG {} ({:?})", self.group, self.convention)
    }
}

/// A failed lookup, or the original cause of a table or subduction failure.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum CatalogError {
    #[error("{catalog}: no point named {label:?}")]
    UnknownPoint { catalog: Catalog, label: String },
    /// Pass a candidate to [`Catalog::at`] to select one of the exact keys.
    #[error("{catalog}: point {label:?} matches several wave vectors: {candidates:?}")]
    AmbiguousPoint {
        catalog: Catalog,
        label: String,
        candidates: Vec<KVector>,
    },
    #[error("invalid wave vector {0:?}: expected a positive denominator")]
    InvalidKVector(KVector),
    #[error("{catalog}: no point at the exact key {k:?}")]
    UnknownKVector { catalog: Catalog, k: KVector },
    #[error("{catalog}: no irrep named {label:?} in the selection")]
    UnknownIrrep { catalog: Catalog, label: String },
    /// Candidates are the matching CDML labels, in source order.
    #[error("{catalog}: irrep {label:?} matches several CDML labels: {candidates:?}")]
    AmbiguousIrrep {
        catalog: Catalog,
        label: String,
        candidates: Vec<&'static str>,
    },
    #[error("{catalog}: point cannot be pulled back through a dataset of SG {detected}")]
    ForeignDataset {
        catalog: Catalog,
        detected: SpaceGroupNumber,
    },
    #[error("{0}")]
    Setting(#[from] DataHallError),
    #[error("{0}")]
    Coordinate(#[from] FrameError),
    #[error("{0}")]
    CharacterTable(#[from] CharacterTableError),
    #[error("{0}")]
    Isotropy(#[from] IsotropyError),
    #[error("{0}")]
    Embedding(#[from] Box<SubductionError>),
    #[error("{0}")]
    FullStar(#[from] Box<FullStarError>),
}

impl SpaceGroupNumber {
    /// Query stored data without claiming that an external cell uses this setting.
    pub const fn catalog(self, convention: LabelConvention) -> Catalog {
        Catalog {
            group: self,
            convention,
        }
    }
}

impl DataHallSetting {
    /// Query the catalogue of this verified setting.
    pub const fn catalog(self, convention: LabelConvention) -> Catalog {
        self.group().catalog(convention)
    }
}

impl Catalog {
    pub const fn group(self) -> SpaceGroupNumber {
        self.group
    }

    pub const fn convention(self) -> LabelConvention {
        self.convention
    }

    /// Borrow summaries in database key order `(kx, ky, kz, denominator)`, not fractional order.
    pub fn points(self) -> impl ExactSizeIterator<Item = CatalogPoint> + DoubleEndedIterator {
        query::kpoints_of(self.group.get() as u8, self.convention)
            .iter()
            .map(move |summary| CatalogPoint {
                catalog: self,
                summary,
            })
    }

    /// Select one point by literal CDML symbol or normalized BC symbol.
    pub fn point(self, label: &str) -> Result<CatalogPoint, CatalogError> {
        let bc = (self.convention == LabelConvention::Bc).then(|| normalize_bc_label(label));
        let mut matches = self
            .points()
            .filter(|point| match bc.as_deref() {
                Some(wanted) => point.labels().bc.as_deref() == Some(wanted),
                None => point.labels().cdml == label,
            })
            .peekable();
        match matches.next() {
            None => Err(CatalogError::UnknownPoint {
                catalog: self,
                label: label.into(),
            }),
            Some(first) if matches.peek().is_none() => Ok(first),
            Some(first) => Err(CatalogError::AmbiguousPoint {
                catalog: self,
                label: label.into(),
                candidates: iter::once(first)
                    .chain(matches)
                    .map(CatalogPoint::k_vector)
                    .collect(),
            }),
        }
    }

    /// Match the stored numerator and denominator exactly, without reduction.
    pub fn at(self, k: KVector) -> Result<CatalogPoint, CatalogError> {
        if k.denominator <= 0 {
            return Err(CatalogError::InvalidKVector(k));
        }
        self.points()
            .find(|point| point.k_vector() == k)
            .ok_or(CatalogError::UnknownKVector { catalog: self, k })
    }

    /// Select one visible irrep across all points, including CDML spinors.
    pub fn irrep(self, label: &str) -> Result<&'static IrrepRecord, CatalogError> {
        self.select_irrep(label, query::irreps_of(self.group.get() as u8).iter())
    }

    fn select_irrep(
        self,
        label: &str,
        records: impl Iterator<Item = &'static IrrepRecord>,
    ) -> Result<&'static IrrepRecord, CatalogError> {
        let mut matches = query::matching_irreps(records, label, self.convention).peekable();
        match matches.next() {
            None => Err(CatalogError::UnknownIrrep {
                catalog: self,
                label: label.into(),
            }),
            Some(first) if matches.peek().is_none() => Ok(first),
            Some(first) => Err(CatalogError::AmbiguousIrrep {
                catalog: self,
                label: label.into(),
                candidates: iter::once(first).chain(matches).map(|row| row.ml).collect(),
            }),
        }
    }

    /// Bind a single-valued condensing irrep and its direction to the tabulated embedding.
    pub fn embedding(
        self,
        condensing: &str,
        direction: IsotropyDirection<'_>,
    ) -> Result<BoundEmbedding, CatalogError> {
        self.bind(self.irrep(condensing)?, direction)
    }

    fn bind(
        self,
        row: &'static IrrepRecord,
        direction: IsotropyDirection<'_>,
    ) -> Result<BoundEmbedding, CatalogError> {
        let subgroup =
            isotropy_subgroup_for_direction(row.sg, row.ml, LabelConvention::Cdml, direction)?;
        subgroup.id()?.embedding(self.convention)
    }
}

impl IsotropyId {
    /// Use this specific row's geometry, even if the label would be ambiguous.
    /// The convention is used only for subsequent probe lookups.
    pub fn embedding(self, convention: LabelConvention) -> Result<BoundEmbedding, CatalogError> {
        let subgroup = self.subgroup();
        let group =
            SpaceGroupNumber::new(subgroup.parent_sg).expect("isotropy owner is a space group");
        let embedding = SubgroupEmbedding::from_isotropy_subgroup(&subgroup).map_err(Box::new)?;
        Ok(BoundEmbedding {
            catalog: group.catalog(convention),
            id: self,
            subgroup,
            embedding,
        })
    }
}

/// One immutable source summary. Its exact key and visible rows cannot be edited independently.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CatalogPoint {
    catalog: Catalog,
    summary: &'static KPointSummary,
}

impl CatalogPoint {
    pub fn labels(self) -> &'static IrrepLabels {
        &self.summary.labels
    }

    pub fn k_vector(self) -> KVector {
        let (x, y, z, denominator) = self.summary.coords;
        KVector::new([x, y, z], denominator)
    }

    /// Borrow only the rows visible in this convention, in database order.
    pub fn records(
        self,
    ) -> impl ExactSizeIterator<Item = &'static IrrepRecord> + DoubleEndedIterator {
        self.summary.records()
    }

    /// Disambiguate a group-wide label by restricting the lookup to this point.
    pub fn irrep(self, label: &str) -> Result<&'static IrrepRecord, CatalogError> {
        self.catalog.select_irrep(label, self.records())
    }

    /// Select a direction after resolving a potentially ambiguous group-wide label.
    pub fn embedding(
        self,
        condensing: &str,
        direction: IsotropyDirection<'_>,
    ) -> Result<BoundEmbedding, CatalogError> {
        self.catalog.bind(self.irrep(condensing)?, direction)
    }

    pub fn is_point(self) -> bool {
        self.records().all(IrrepRecord::is_point)
    }

    /// Pull this point back by Pᵀ after checking the dataset group and data Hall.
    /// This does not verify field symmetries or wrap the resulting coordinate.
    pub fn input_coordinate(self, dataset: &SpaceGroup) -> Result<KPoint<InputCell>, CatalogError> {
        let setting = dataset.data_hall_setting()?;
        if setting.group() != self.catalog.group {
            return Err(CatalogError::ForeignDataset {
                catalog: self.catalog,
                detected: setting.group(),
            });
        }
        let k = setting.to_standard_k(self.coordinate()?);
        Ok(dataset.input_to_standard()?.pullback_k(k)?)
    }

    /// Fractional data-Hall coordinates, with no reciprocal-lattice reduction.
    pub fn coordinate(self) -> Result<KPoint<DataHall>, CatalogError> {
        let k = self.k_vector();
        let components = k
            .numerators
            .map(|n| f64::from(n) / f64::from(k.denominator));
        Ok(KPoint::try_new(components)?)
    }

    /// Align only visible rows; [`query::character_table`] instead uses all rows.
    pub fn character_table(self) -> Result<CharacterTable, CatalogError> {
        Ok(query::character_table_from_records(
            self.catalog.group,
            self.k_vector(),
            self.records(),
        )?)
    }
}

/// A generated isotropy record and its validated embedding, reusable across probes.
#[derive(Debug)]
pub struct BoundEmbedding {
    catalog: Catalog,
    id: IsotropyId,
    subgroup: IsotropySubgroup,
    embedding: SubgroupEmbedding,
}

impl BoundEmbedding {
    /// Recover the exact row without a label or ordinal search.
    pub const fn id(&self) -> IsotropyId {
        self.id
    }

    /// The parent catalogue from which this binding was issued.
    pub fn catalog(&self) -> Catalog {
        self.catalog
    }

    pub fn subgroup(&self) -> &IsotropySubgroup {
        &self.subgroup
    }

    pub fn embedding(&self) -> &SubgroupEmbedding {
        &self.embedding
    }

    /// Restrict an independently selected parent probe in the same label convention.
    pub fn subduce_full_star(&self, probe: &str) -> Result<FullStarSubduction, CatalogError> {
        self.subduce_record(self.catalog.irrep(probe)?)
    }

    /// Restrict an exact generated record, e.g. one disambiguated by [`CatalogPoint::irrep`].
    /// Unlike label lookup, this uses source identity independently of the display convention.
    pub fn subduce_record(
        &self,
        record: &'static IrrepRecord,
    ) -> Result<FullStarSubduction, CatalogError> {
        Ok(
            subduce_full_star_with_embedding(&self.subgroup, &self.embedding, record)
                .map_err(Box::new)?,
        )
    }
}

#[cfg(test)]
mod tests {
    use std::error::Error;
    use std::ptr;

    use super::*;
    use crate::HallNumber;
    use crate::irrep::LabelConvention::{Bc, Cdml};

    #[test]
    fn bc_aliases_require_the_exact_stored_key() -> Result<(), CatalogError> {
        let group = SpaceGroupNumber::new(1).unwrap();
        let bc = group.catalog(Bc);
        let gamma = KVector::new([0; 3], 1);
        let z = KVector::new([0, 0, 1], 2);
        for label in ["Γ", r"\Gamma"] {
            assert!(matches!(bc.point(label), Err(CatalogError::AmbiguousPoint {
                candidates, ..
            }) if candidates == [gamma, z]));
        }
        assert!(matches!(bc.irrep("Γ₁"), Err(CatalogError::AmbiguousIrrep {
            candidates, ..
        }) if candidates == ["GM1", "Z1"]));
        assert_eq!(bc.at(gamma)?.irrep("Γ1")?.ml, "GM1");
        assert_eq!(bc.at(z)?.irrep(r"\Gamma_{1}")?.ml, "Z1");
        assert_eq!(bc.at(z)?.coordinate()?.components(), [0., 0., 0.5]);
        let path = bc.at(z)?.embedding("Γ1", IsotropyDirection::Label("P1"))?;
        assert_eq!(path.subgroup().irrep_ml, "Z1");
        assert!(matches!(
            path.subduce_full_star("Γ1"),
            Err(CatalogError::AmbiguousIrrep { .. })
        ));
        let result = path.subduce_record(bc.at(gamma)?.irrep("Γ1")?)?;
        assert_eq!((result.parent_ml(), result.covered_dimension()), ("GM1", 1));
        assert_eq!(bc.point("B")?.irrep("B1")?.ml, "X1");
        assert!(matches!(
            bc.point("GM"),
            Err(CatalogError::UnknownPoint { .. })
        ));
        assert!(matches!(
            bc.at(KVector::new([0; 3], 0)),
            Err(CatalogError::InvalidKVector(_))
        ));
        for k in [
            KVector::new([0, 0, 2], 4),
            group.catalog(Cdml).point("V")?.k_vector(),
        ] {
            assert!(matches!(bc.at(k), Err(CatalogError::UnknownKVector { .. })));
        }
        Ok(())
    }

    #[test]
    fn input_coordinates_check_the_source_and_do_not_wrap() -> Result<(), Box<dyn Error>> {
        let crystal = crate::Crystal::new(
            [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
            vec![[0.; 3]],
            vec![1],
        )?;
        let mut data = crystal.analyze().dataset()?;
        let db = data.data_hall_setting()?.catalog(Cdml);
        let r = db.point("R")?;
        data.transformation_matrix = [[1., 2., 0.], [0., 1., 0.], [0., 0., 1.]];
        data.origin_shift = [0.3, -0.2, 0.1];
        assert_eq!(r.input_coordinate(&data)?.components(), [0.5, 1.5, 0.5]);
        let foreign = SpaceGroupNumber::new(1)
            .unwrap()
            .catalog(Cdml)
            .point("GM")?;
        assert!(matches!(
            foreign.input_coordinate(&data),
            Err(CatalogError::ForeignDataset { .. })
        ));
        data.hall_number = 1;
        assert!(matches!(
            r.input_coordinate(&data),
            Err(CatalogError::Setting(DataHallError::Mismatch { .. }))
        ));
        Ok(())
    }

    #[test]
    fn table_rows_belong_to_the_visible_source_summary() -> Result<(), CatalogError> {
        let group = SpaceGroupNumber::new(1).unwrap();
        let setting = DataHallSetting::verify(group, HallNumber::new(1).unwrap()).unwrap();
        let cdml = setting.catalog(Cdml);
        assert_eq!((cdml.group(), cdml.convention()), (group, Cdml));
        assert_eq!(cdml.points().len(), 8);
        let gamma = cdml.point("GM")?;
        assert!(gamma.is_point());
        assert!(ptr::eq(gamma.labels(), &setting.kpoints(Cdml)[0].labels));
        let spinor = cdml.irrep("GM2")?;
        assert!(spinor.spinor && ptr::eq(spinor, gamma.irrep("GM2")?));
        assert!(gamma.irrep("Z1").is_err());
        let visible = setting.catalog(Bc).at(gamma.k_vector())?;
        assert!(visible.irrep("Γ2").is_err());
        let table = visible.character_table()?;
        assert_eq!(table.rows().len(), 1);
        assert!(ptr::eq(
            table.rows().next().unwrap().irrep(),
            cdml.irrep("GM1")?
        ));
        assert_eq!(
            query::character_table(group, gamma.k_vector())?
                .rows()
                .len(),
            2
        );
        Ok(())
    }

    #[test]
    fn gm4_p1_restricts_the_independent_x_probe_to_sg83() -> Result<(), CatalogError> {
        let group = SpaceGroupNumber::new(221).unwrap();
        for (convention, irrep, probe) in [(Cdml, "GM4+", "X1+"), (Bc, "Γ₄⁺", r"X_{1}^+")] {
            let bound = group
                .catalog(convention)
                .embedding(irrep, IsotropyDirection::Label("P1"))?;
            assert_eq!(bound.catalog().convention(), convention);
            assert_eq!(bound.subgroup().irrep_ml, "GM4+");
            assert_eq!(bound.embedding().ordinal(), 12400);
            let report = bound.subduce_full_star(probe)?;
            assert_eq!((report.ordinal(), report.subgroup_sg()), (12400, 83));
            assert_eq!((report.parent_ml(), report.covered_dimension()), ("X1+", 3));
            let mut terms: Vec<_> = report
                .blocks()
                .iter()
                .map(|block| {
                    let [target] = block.targets() else {
                        panic!("expected one target per block")
                    };
                    (target.irnumber, block.star_size(), target.multiplicity)
                })
                .collect();
            terms.sort_unstable();
            assert_eq!(terms, [(Some(4099), 2, 1), (Some(4115), 1, 1)]);
            let error = bound.subduce_full_star("GM10").unwrap_err();
            match convention {
                Cdml => {
                    assert!(error.source().is_some());
                    assert!(matches!(error, CatalogError::FullStar(cause)
                        if matches!(*cause, FullStarError::Subduction(SubductionError::UnsupportedCharacterSpace { .. }))));
                }
                Bc => assert!(matches!(error, CatalogError::UnknownIrrep { .. })),
            }
        }
        Ok(())
    }
}
