//! Borrow an embedding and restrict a generated parent probe in its own frames.
//!
//! [`SubgroupEmbedding::with_scope`] validates the record and borrows the actual
//! embedding, including its setting and child origin. Each call issues a fresh
//! embedding identity. An explicit [`SubgroupEmbedding::probe_embedding`] is
//! not required to equal the frozen convention: the scope uses that actual
//! transform, not a proof that it is the tabulated order-parameter stabilizer.
//! [`EmbeddingScope::with_probe`] checks table membership
//! and binds a second identity to one single-valued representation. Even nested
//! calls on the same data cannot exchange scoped values. Raw coordinates and
//! legacy reports are readable, but cannot be imported as scoped proofs.
//!
//! Here the condensing irrep selects the embedding; the probe need not be the
//! condensing irrep. The three parent arms split into two child stars.
//!
//! ```
//! use cryspglib::irrep::LabelConvention::Cdml;
//! use cryspglib::irrep::isotropy::{
//!     IsotropyDirection, irrep_by_label, isotropy_subgroup_for_direction,
//! };
//! use cryspglib::irrep::subduction::SubgroupEmbedding;
//!
//! let subgroup = isotropy_subgroup_for_direction(
//!     221, "GM4+", Cdml, IsotropyDirection::Label("P1"),
//! ).unwrap();
//! let embedding = SubgroupEmbedding::from_isotropy_subgroup(&subgroup).unwrap();
//! let record = irrep_by_label(221, "X1+", Cdml).unwrap();
//! let dimension = embedding.with_scope(&subgroup, |scope| {
//!     scope.with_probe(record, |probe| {
//!         let k = probe.seed_k()?;
//!         let q = scope.fold_wave_vector(&k)?;
//!         let result = scope.subduce_full_star(probe)?;
//!         assert_eq!(result.report().blocks().len(), 2);
//!         let block = result.block_at(&q)?.expect("folded seed");
//!         Ok(block.block_dimension())
//!     })
//! }).unwrap();
//! assert_eq!(dimension, 2);
//! ```

use std::marker::PhantomData;

use super::star::decompose::{
    FullStarBlock, FullStarError, FullStarSubduction, subduce_full_star_with_embedding,
};
use super::{
    Lattice, SubductionError, SubgroupEmbedding, Vec3R, exact_primitive_basis, inline_k_vector,
    validate_record_and_embedding,
};
use crate::irrep::isotropy::IsotropySubgroup;
use crate::irrep::query;
use crate::irrep::types::{IrrepRecord, SingleValuedIrrep, generated_data::ISOTROPY_SUBGROUPS};

// A lifetime both consumed and returned cannot be shortened to unify two calls.
type Brand<'id> = PhantomData<fn(&'id ()) -> &'id ()>;
type Origin<'embedding, 'rep> = (Brand<'embedding>, Brand<'rep>);

/// One checked borrow of an isotropy record and its exact embedding.
///
/// A probe cannot be applied in a second scope, even on the same embedding:
///
/// ```compile_fail
/// use cryspglib::irrep::isotropy::IsotropySubgroup;
/// use cryspglib::irrep::{subduction::SubgroupEmbedding, types::IrrepRecord};
/// fn mixed(e: &SubgroupEmbedding, h: &IsotropySubgroup, record: &IrrepRecord) {
///     let _ = e.with_scope(h, |outer| {
///         outer.with_probe(record, |probe| {
///             e.with_scope(h, |inner| {
///                 inner.subduce_full_star(probe)?;
///                 Ok(())
///             })
///         })
///     });
/// }
/// ```
///
/// ```compile_fail,E0451
/// use cryspglib::irrep::subduction::{SubgroupEmbedding, scoped::EmbeddingScope};
/// fn replace<'e>(old: EmbeddingScope<'e>, embedding: &'e SubgroupEmbedding) {
///     let _ = EmbeddingScope { embedding, ..old };
/// }
/// ```
#[derive(Debug, Clone, Copy)]
pub struct EmbeddingScope<'embedding> {
    subgroup: &'embedding IsotropySubgroup,
    embedding: &'embedding SubgroupEmbedding,
    brand: Brand<'embedding>,
}

impl SubgroupEmbedding {
    /// Recheck the public record against the generated tables and this embedding
    /// before invoking `run`. Returns the original validation or engine error.
    /// The scope cannot escape, including through the return value.
    ///
    /// ```compile_fail
    /// use cryspglib::irrep::{isotropy::IsotropySubgroup, subduction::SubgroupEmbedding};
    /// fn escape(e: &SubgroupEmbedding, h: &IsotropySubgroup) {
    ///     let _ = e.with_scope(h, |scope| Ok(scope));
    /// }
    /// ```
    pub fn with_scope<T>(
        &self,
        subgroup: &IsotropySubgroup,
        run: impl for<'e> FnOnce(EmbeddingScope<'e>) -> Result<T, FullStarError>,
    ) -> Result<T, FullStarError> {
        validate_record_and_embedding(subgroup, self)?;

        // The shared geometry check has already validated the ordinal, owner,
        // k and embedding. Check the remaining public descriptors as well.
        // Isotropy lookups store raw BC; accept equivalent normalized spelling
        // without treating the missing-label marker as a CDML fallback.
        let stored = &ISOTROPY_SUBGROUPS[subgroup.ordinal];
        let owner_matches = query::irreps_of(subgroup.parent_sg)
            .iter()
            .find(|row| row.ml == subgroup.irrep_ml)
            .is_some_and(|row| {
                row.dim == subgroup.irrep_dim
                    && (row.bc == subgroup.irrep_bc || row.labels() == subgroup.labels())
            });
        if !owner_matches
            || query::sg_info(subgroup.parent_sg).map(|info| info.0) != Some(subgroup.parent_symbol)
            || subgroup.record.symbol != stored.symbol
            || subgroup.record.schoenflies != stored.schoenflies
            || subgroup.record.direction_dim != stored.direction_dim
            || subgroup.record.direction_free != stored.direction_free
        {
            return Err(SubductionError::StaleIsotropyRecord {
                ordinal: subgroup.ordinal,
            }
            .into());
        }
        run(EmbeddingScope {
            subgroup,
            embedding: self,
            brand: PhantomData,
        })
    }
}

impl<'e> EmbeddingScope<'e> {
    /// The validated embedding, borrowed rather than cloned or rebuilt.
    pub fn embedding(&self) -> &SubgroupEmbedding {
        self.embedding
    }

    /// Bind a canonical single-valued probe to this embedding and a fresh
    /// representation identity. A copy, even unmodified, or a row from another
    /// parent is a [`SubductionError::ForeignProbe`]. An in-table spinor is an
    /// explicit [`SubductionError::UnsupportedCharacterSpace`].
    pub fn with_probe<T>(
        &self,
        record: &IrrepRecord,
        run: impl for<'rep> FnOnce(ParentProbe<'e, 'rep>) -> Result<T, FullStarError>,
    ) -> Result<T, FullStarError> {
        // Recover a static table borrow in O(1). A copied row keeps its ID,
        // so the ID alone is not a witness. Check origin before family.
        let parent = self.embedding.parent_sg();
        let stored = record
            .id()
            .lookup()
            .filter(|row| std::ptr::eq(*row, record) && row.sg == parent)
            .ok_or(SubductionError::ForeignProbe {
                sg: parent,
                ml: record.ml,
            })?;
        let single = stored.as_single_valued().ok_or_else(|| {
            SubductionError::UnsupportedCharacterSpace {
                sg: parent,
                ml: stored.ml.to_owned(),
            }
        })?;
        run(ParentProbe {
            single,
            origin: (self.brand, PhantomData),
        })
    }

    /// Fold a parent point exactly as `q = Tᵀ k`, retaining both identities.
    pub fn fold_wave_vector<'rep>(
        &self,
        parent: &ParentWaveVector<'e, 'rep>,
    ) -> Result<ChildWaveVector<'e, 'rep>, SubductionError> {
        Ok(ChildWaveVector {
            q: super::fold_wave_vector(self.embedding.transform(), &parent.k)?,
            _origin: parent.origin,
        })
    }

    /// Restrict the entire star, including all components of a compound probe.
    /// Uses [`subduce_full_star_with_embedding`] with the original borrowed
    /// geometry; missing data and reconstruction failures are propagated.
    pub fn subduce_full_star<'rep>(
        &self,
        probe: ParentProbe<'e, 'rep>,
    ) -> Result<ScopedFullStar<'e, 'rep>, FullStarError> {
        let report =
            subduce_full_star_with_embedding(self.subgroup, self.embedding, probe.record())?;
        Ok(ScopedFullStar {
            report,
            _origin: probe.origin,
        })
    }
}

/// A checked parent representation chosen independently of the condensing irrep.
///
/// A second binding cannot use a point from the first representation:
///
/// ```compile_fail
/// use cryspglib::irrep::{subduction::scoped::EmbeddingScope, types::IrrepRecord};
/// fn mixed(scope: &EmbeddingScope<'_>, a: &IrrepRecord, b: &IrrepRecord) {
///     let _ = scope.with_probe(a, |first| {
///         let q = scope.fold_wave_vector(&first.seed_k()?)?;
///         scope.with_probe(b, |second| {
///             let result = scope.subduce_full_star(second)?;
///             let _ = result.block_at(&q)?;
///             Ok(())
///         })
///     });
/// }
/// ```
///
/// ```compile_fail,E0451
/// use cryspglib::irrep::{subduction::scoped::ParentProbe, types::SingleValuedIrrep};
/// fn replace(old: ParentProbe<'_, '_>, single: SingleValuedIrrep<'static>) {
///     let _ = ParentProbe { single, ..old };
/// }
/// ```
#[derive(Debug, Clone, Copy)]
pub struct ParentProbe<'e, 'rep> {
    single: SingleValuedIrrep<'static>,
    origin: Origin<'e, 'rep>,
}

impl<'e, 'rep> ParentProbe<'e, 'rep> {
    /// The original generated record. This raw reference is not a scoped probe.
    pub fn record(self) -> &'static IrrepRecord {
        self.single.record()
    }

    /// The selected arm of the parent row, before folding or reduction.
    pub fn seed_k(self) -> Result<ParentWaveVector<'e, 'rep>, SubductionError> {
        Ok(ParentWaveVector {
            k: inline_k_vector(self.record())?,
            origin: self.origin,
        })
    }
}

/// An exact parent-frame wave vector of one scoped representation.
#[derive(Debug, Clone, Copy)]
pub struct ParentWaveVector<'e, 'rep> {
    k: Vec3R,
    origin: Origin<'e, 'rep>,
}

impl ParentWaveVector<'_, '_> {
    /// Unbranded parent reciprocal coordinates for inspection.
    pub fn coordinates(&self) -> &Vec3R {
        &self.k
    }
}

/// An unreduced wave vector in the child frame, not another parent input.
///
/// ```compile_fail,E0308
/// use cryspglib::irrep::subduction::scoped::{ChildWaveVector, EmbeddingScope};
/// fn fold_twice<'e, 'r>(scope: &EmbeddingScope<'e>, q: &ChildWaveVector<'e, 'r>) {
///     let _ = scope.fold_wave_vector(q);
/// }
/// ```
#[derive(Debug, Clone, Copy)]
pub struct ChildWaveVector<'e, 'rep> {
    q: Vec3R,
    _origin: Origin<'e, 'rep>,
}

impl ChildWaveVector<'_, '_> {
    /// Unbranded child reciprocal coordinates for inspection.
    pub fn coordinates(&self) -> &Vec3R {
        &self.q
    }
}

/// A complete restriction carrying the embedding and probe identities.
/// The raw report cannot replace the one produced by the engine.
///
/// ```compile_fail,E0451
/// use cryspglib::irrep::subduction::{scoped::ScopedFullStar, star::decompose::FullStarSubduction};
/// fn replace(old: ScopedFullStar<'_, '_>, report: FullStarSubduction) {
///     let _ = ScopedFullStar { report, ..old };
/// }
/// ```
#[derive(Debug)]
pub struct ScopedFullStar<'e, 'rep> {
    report: FullStarSubduction,
    _origin: Origin<'e, 'rep>,
}

impl<'e, 'rep> ScopedFullStar<'e, 'rep> {
    /// Read the original full-star report without recomputing it.
    pub fn report(&self) -> &FullStarSubduction {
        &self.report
    }

    /// Find the child block carrying this folded point. Test every point, not
    /// just the representative, modulo the exact child reciprocal lattice.
    /// In particular, a centred child need not identify all integer shifts.
    pub fn block_at(
        &self,
        child: &ChildWaveVector<'e, 'rep>,
    ) -> Result<Option<&FullStarBlock>, SubductionError> {
        let cell = Lattice::new(exact_primitive_basis(self.report.subgroup_sg())?)?;
        let reciprocal = cell.reciprocal()?;
        for block in self.report.blocks() {
            for point in block.points() {
                if reciprocal.same_mod(point.q(), &child.q)? {
                    return Ok(Some(block));
                }
            }
        }
        Ok(None)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::irrep::LabelConvention::Cdml;
    use crate::irrep::isotropy::{
        IsotropyDirection, irrep_by_label, isotropy_subgroup_for_direction,
    };
    use crate::irrep::subduction::{Rat, SubductionComponent};

    fn subgroup(sg: u8, ml: &str, direction: &str) -> IsotropySubgroup {
        isotropy_subgroup_for_direction(sg, ml, Cdml, IsotropyDirection::Label(direction))
            .expect("pinned isotropy record")
    }

    #[test]
    fn explicit_and_database_frames_are_not_interchangeable() -> Result<(), FullStarError> {
        let h = subgroup(1, "X1", "P1");
        let x = irrep_by_label(1, "X1", Cdml).unwrap();
        let stored = SubgroupEmbedding::from_isotropy_subgroup(&h)?;
        let explicit = SubgroupEmbedding::probe_embedding(
            &h,
            [[4, 0, 0], [0, 1, 0], [0, 0, 2]],
            2,
            [0, 0, 0, 1],
        )?;
        // A different admissible basis changes T; the scope must never
        // substitute the frozen convention after validating the parent row.
        let fold = |embedding: &SubgroupEmbedding| {
            embedding.with_scope(&h, |scope| {
                scope.with_probe(x, |probe| {
                    Ok(*scope.fold_wave_vector(&probe.seed_k()?)?.coordinates())
                })
            })
        };
        assert_eq!(fold(&stored)?, Vec3R::new([Rat::ONE, Rat::ZERO, Rat::ZERO]));
        assert_eq!(
            fold(&explicit)?,
            Vec3R::new([Rat::new(1, 2)?, Rat::ZERO, Rat::ZERO])
        );
        Ok(())
    }

    #[test]
    fn one_borrow_supports_multiple_independently_checked_probes() -> Result<(), FullStarError> {
        let h = subgroup(221, "GM4+", "P1");
        let e = SubgroupEmbedding::from_isotropy_subgroup(&h)?;
        let x = irrep_by_label(221, "X1+", Cdml).unwrap();
        let gamma = irrep_by_label(221, "GM3+", Cdml).unwrap();
        e.with_scope(&h, |scope| {
            assert!(std::ptr::eq(scope.embedding(), &e));
            scope.with_probe(x, |probe| {
                assert!(std::ptr::eq(probe.record(), x));
                let k = probe.seed_k()?;
                let q = scope.fold_wave_vector(&k)?;
                let result = scope.subduce_full_star(probe)?;
                let report = result.report();
                assert_eq!(report.seed_k(), k.coordinates());
                assert_eq!(
                    q.coordinates(),
                    &Vec3R::new([Rat::ZERO, Rat::new(-1, 2)?, Rat::ZERO])
                );
                assert_eq!(report.parent_source_identity(), x.source_identity());
                assert_eq!((report.ordinal(), report.subgroup_sg()), (12400, 83));
                assert_eq!((report.covered_dimension(), report.blocks().len()), (3, 2));
                let block = result.block_at(&q)?.expect("folded X seed");
                assert_eq!(block.block_dimension(), 2);
                assert_eq!(block.targets()[0].irnumber, Some(4099));
                Ok(())
            })?;
            scope.with_probe(gamma, |probe| {
                let result = scope.subduce_full_star(probe)?;
                assert_eq!(result.report().blocks().len(), 1);
                assert_eq!(result.report().covered_dimension(), 2);
                Ok(())
            })
        })
    }

    #[test]
    fn centred_child_keeps_the_seed_separate_from_its_conjugate() -> Result<(), FullStarError> {
        // In I222, +(1/2,1/2,1/2) and its negative differ by an integer
        // vector, but not a reciprocal one. The first block is the conjugate.
        let h = subgroup(23, "GM1", "P1");
        let e = SubgroupEmbedding::from_isotropy_subgroup(&h)?;
        let w = irrep_by_label(23, "W1W1", Cdml).unwrap();
        e.with_scope(&h, |scope| {
            scope.with_probe(w, |probe| {
                let q = scope.fold_wave_vector(&probe.seed_k()?)?;
                let result = scope.subduce_full_star(probe)?;
                let block = result.block_at(&q)?.expect("seed block");
                assert!(std::ptr::eq(block, &result.report().blocks()[1]));
                assert_eq!(
                    block.targets()[0].component,
                    SubductionComponent::RealificationSeed { irnumber: 716 }
                );
                Ok(())
            })
        })
    }

    #[test]
    fn stale_or_mismatched_context_does_not_enter_the_scope() {
        let h = subgroup(221, "GM4+", "P1");
        let e = SubgroupEmbedding::from_isotropy_subgroup(&h).unwrap();
        let reject = |candidate: &IsotropySubgroup| {
            e.with_scope::<()>(candidate, |_| panic!("invalid scope issued"))
                .unwrap_err()
        };
        let mut shifted = h;
        shifted.record.origin[0] += 1;
        let mut mislabeled = h;
        mislabeled.irrep_bc = "Γ999";
        let mut wrong_dimension = h;
        wrong_dimension.record.direction_dim = 0;
        for stale in [shifted, mislabeled, wrong_dimension] {
            assert_eq!(
                reject(&stale),
                FullStarError::Subduction(SubductionError::StaleIsotropyRecord {
                    ordinal: h.ordinal
                })
            );
        }
        for other in [subgroup(221, "GM4+", "P2"), subgroup(83, "GM1+", "P1")] {
            assert!(matches!(
                reject(&other),
                FullStarError::Subduction(SubductionError::EmbeddingContextMismatch { .. })
            ));
        }
    }

    #[test]
    fn normalized_and_unavailable_bc_metadata_are_not_stale() -> Result<(), FullStarError> {
        let mut gamma = subgroup(1, "GM1", "P1");
        gamma.irrep_bc = "Γ1";
        let missing = subgroup(1, "U1", "P1");
        assert_eq!(missing.irrep_bc, "***");
        for h in [gamma, missing] {
            let e = SubgroupEmbedding::from_isotropy_subgroup(&h)?;
            e.with_scope(&h, |_| Ok(()))?;
        }
        Ok(())
    }

    #[test]
    fn membership_precedes_the_representation_family_check() -> Result<(), FullStarError> {
        let h = subgroup(221, "GM4+", "P1");
        let e = SubgroupEmbedding::from_isotropy_subgroup(&h)?;
        let copy = *irrep_by_label(221, "GM1+", Cdml).unwrap();
        let foreign = irrep_by_label(83, "GM1+", Cdml).unwrap();
        let spinor = query::irreps_of(221).iter().find(|row| row.spinor).unwrap();
        let mut altered = *spinor;
        altered.spinor = false;
        e.with_scope(&h, |scope| {
            let reject = |record: &IrrepRecord| {
                scope
                    .with_probe::<()>(record, |_| panic!("invalid probe issued"))
                    .unwrap_err()
            };
            for record in [&copy, foreign, &altered] {
                assert_eq!(
                    reject(record),
                    FullStarError::Subduction(SubductionError::ForeignProbe {
                        sg: 221,
                        ml: record.ml
                    })
                );
            }
            assert!(matches!(
                reject(spinor),
                FullStarError::Subduction(SubductionError::UnsupportedCharacterSpace {
                    sg: 221,
                    ..
                })
            ));
            Ok(())
        })
    }
}
