//! Continuous ordinary subduction in a fixed verified embedding.
//!
//! The first source is SG1 PIR 9 (GP1GQ1): a scalar translation character
//! and its conjugate. Coinciding momentum classes never discard either copy.

use super::super::fold_wave_vector;
use super::{
    ArmCharacterSource, Complex64, ExactSeitz, FoldArm, FullStarBlock, FullStarError,
    IDENTITY_ROTATION, IsotropySubgroup, Lattice, StarError, SubgroupEmbedding, Vec3R, bloch_phase,
    build_block, exact_primitive_basis, fold_arms, physical_line::verification_operations,
    reconstruct_on, validate_record_and_embedding,
};

/// Exact boundary classification of the SG1 general volume at a parameter.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P1VolumePoint {
    /// Unreduced positive wave vector in the child conventional frame.
    pub child_wave_vector: Vec3R,
    /// Whether the two characters coincide on the parent translation lattice.
    pub parent_collision: bool,
    /// Whether the two characters coincide on the child translation lattice.
    /// Exactly here they share one stored child CIR, of multiplicity two.
    pub child_collision: bool,
}

fn validate_p1_context(
    subgroup: &IsotropySubgroup,
    embedding: &SubgroupEmbedding,
) -> Result<(), FullStarError> {
    validate_record_and_embedding(subgroup, embedding)?;
    if embedding.parent_sg() != 1 {
        return Err(StarError::EmbeddingParentMismatch {
            star_parent_sg: 1,
            embedding_parent_sg: embedding.parent_sg(),
        }
        .into());
    }
    // The verified subgroup of a pure translation group can only be P1.
    Ok(())
}

fn classify(embedding: &SubgroupEmbedding, k: &Vec3R) -> Result<P1VolumePoint, FullStarError> {
    // 2k is integral iff each reduced denominator divides two. Neither
    // multiply large numerators by two nor snap a near-boundary value to f64.
    fn half_integral(k: &Vec3R) -> bool {
        k.as_array().iter().all(|p| p.denominator() <= 2)
    }
    let q = fold_wave_vector(embedding.transform(), k)?;
    Ok(P1VolumePoint {
        child_wave_vector: q,
        parent_collision: half_integral(k),
        child_collision: half_integral(&q),
    })
}

/// Classify the full parameter domain of SG1 PIR 9 by exact congruences.
///
/// For x_parent = T x_child + origin, the boundary sets are the points
/// where 2k or 2 Tᵀk is integral. This tests membership, not a finite sample.
pub fn classify_p1_volume_with_embedding(
    subgroup: &IsotropySubgroup,
    embedding: &SubgroupEmbedding,
    k: &Vec3R,
) -> Result<P1VolumePoint, FullStarError> {
    validate_p1_context(subgroup, embedding)?;
    classify(embedding, k)
}

pub(super) struct TranslationPair([Vec3R; 2]);

impl TranslationPair {
    pub(super) fn dimension(&self, arms: &[usize]) -> Result<u32, StarError> {
        if let Some(&index) = arms.iter().find(|&&i| i >= self.0.len()) {
            return Err(StarError::UnknownArmIndex {
                index,
                arms: self.0.len(),
            });
        }
        Ok(arms.len() as u32)
    }

    pub(super) fn character(
        &self,
        arms: &[usize],
        op: &ExactSeitz,
    ) -> Result<Complex64, StarError> {
        self.dimension(arms)?;
        if op.rotation() != IDENTITY_ROTATION || !op.translation().is_integral() {
            return Err(StarError::OperationNotInParentGroup { sg: 1 });
        }
        let mut sum = Complex64::new(0.0, 0.0);
        for &index in arms {
            sum += bloch_phase(&self.0[index], op.translation())?;
        }
        Ok(sum)
    }
}

/// Character-level restriction of SG1 PIR 9 at one explicit rational point.
#[derive(Debug)]
pub struct P1VolumeSubduction<'a> {
    subgroup: &'a IsotropySubgroup,
    embedding: &'a SubgroupEmbedding,
    parent_wave_vectors: [Vec3R; 2],
    point: P1VolumePoint,
    blocks: Vec<FullStarBlock>,
    operations: Vec<ExactSeitz>,
    parent_characters: Vec<Complex64>,
    reconstructed: Vec<Complex64>,
}

impl<'a> P1VolumeSubduction<'a> {
    /// The fixed context, independent of the source PIR 9.
    pub const fn subgroup(&self) -> &'a IsotropySubgroup {
        self.subgroup
    }
    /// The verified geometry of the fixed context.
    pub const fn embedding(&self) -> &'a SubgroupEmbedding {
        self.embedding
    }
    /// Source momentum slots: stored seed followed by its whole conjugate.
    pub const fn parent_wave_vectors(&self) -> &[Vec3R; 2] {
        &self.parent_wave_vectors
    }
    /// Exact classification of the queried parameter.
    pub const fn point(&self) -> P1VolumePoint {
        self.point
    }
    /// Decomposed child stars with persistent parent arm indices.
    pub fn blocks(&self) -> &[FullStarBlock] {
        &self.blocks
    }
    /// Parent-frame operations for the two character arrays.
    pub fn verification_operations(&self) -> &[ExactSeitz] {
        &self.operations
    }
    /// Direct parent characters and reconstruction from child targets.
    pub fn reconstruction(&self) -> (&[Complex64], &[Complex64]) {
        (&self.parent_characters, &self.reconstructed)
    }
}

/// Restrict SG1 PIR 9 (GP1GQ1) to a fixed P1 child at a rational k.
///
/// Both arms enter one common fold, solve and reconstruct pipeline. At special
/// points this continues the full physical source; it does not substitute a
/// different fixed parent irrep. Exact arithmetic overflow is reported.
pub fn subduce_p1_volume_with_embedding<'a>(
    subgroup: &'a IsotropySubgroup,
    embedding: &'a SubgroupEmbedding,
    k: Vec3R,
) -> Result<P1VolumeSubduction<'a>, FullStarError> {
    validate_p1_context(subgroup, embedding)?;
    let point = classify(embedding, &k)?;
    let pair = TranslationPair([k, k.checked_neg()?]);
    let folded = fold_arms(
        embedding,
        1,
        &pair.0.map(|wave_vector| FoldArm {
            wave_vector,
            dimension: 1,
        }),
    )?;
    let child_cell = Lattice::new(exact_primitive_basis(1)?)?;
    let child_reciprocal = child_cell.reciprocal()?;
    let evaluator = ArmCharacterSource::TranslationPair(&pair);
    let blocks = folded
        .iter()
        .map(|star| build_block(embedding, &evaluator, star, &child_cell, &child_reciprocal))
        .collect::<Result<Vec<_>, _>>()?;
    let covered = blocks.iter().map(FullStarBlock::block_dimension).sum();
    if covered != 2 {
        return Err(FullStarError::TotalDimensionMismatch {
            expected: 2,
            found: covered,
        });
    }
    let operations = verification_operations(embedding)?;
    let (parent_characters, reconstructed) =
        reconstruct_on(embedding, &evaluator, &blocks, &operations)?;
    Ok(P1VolumeSubduction {
        subgroup,
        embedding,
        parent_wave_vectors: pair.0,
        point,
        blocks,
        operations,
        parent_characters,
        reconstructed,
    })
}
