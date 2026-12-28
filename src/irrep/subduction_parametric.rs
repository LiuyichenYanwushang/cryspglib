//! Continuous ordinary subduction in a fixed verified embedding.
//!
//! These entry points continue an explicit native PIR; they do not replace it
//! with a different fixed parent representation when momenta coincide.

use super::super::fold_wave_vector;
use super::{Mat3I, Rat, SubductionError, strict_sg_hall_ops};
use crate::SpaceGroupNumber;
use crate::exact::{ExactComplex, ExactError, Phase, Surd};
use crate::irrep::archive::PirNumber;
use crate::irrep::subduction::exact_bloch_phase;
use crate::irrep::{BoundEmbedding, Catalog};

#[path = "subduction_parametric_data.rs"]
mod archive_data;

#[cfg(test)]
#[path = "subduction_parametric_packed.rs"]
mod packed;

#[cfg(test)]
#[path = "subduction_parametric_audit.rs"]
mod audit;

#[cfg(test)]
#[path = "subduction_parametric_hex_fixture.rs"]
mod hex_fixture;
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

/// Failure to restrict a continuous native PIR.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum ParametricSubductionError {
    #[error("SG {group} has no registered continuous source for {pir:?}")]
    UnknownSource {
        group: SpaceGroupNumber,
        pir: PirNumber,
    },
    #[error("{pir:?} has {actual} active native parameters, not {requested}")]
    ParameterCount {
        pir: PirNumber,
        requested: usize,
        actual: usize,
    },
    /// Native continuous PIR operation rows do not bind to the parent data Hall frame.
    #[error("SG {sg} PIR {irnumber} is not in the parent data Hall frame")]
    FrameMismatch {
        /// Archive parent space group.
        sg: u8,
        /// Physical archive record number.
        irnumber: u32,
    },
    /// Geometry, arithmetic, target construction, or decomposition failure.
    #[error(transparent)]
    FullStar(Box<FullStarError>),
}

impl From<FullStarError> for ParametricSubductionError {
    fn from(error: FullStarError) -> Self {
        Self::FullStar(Box::new(error))
    }
}

impl From<SubductionError> for ParametricSubductionError {
    fn from(error: SubductionError) -> Self {
        FullStarError::from(error).into()
    }
}
impl From<StarError> for ParametricSubductionError {
    fn from(error: StarError) -> Self {
        FullStarError::from(error).into()
    }
}

type RationalVector = [[i16; 2]; 3];
type Trace = [[i16; 4]; 2];

#[derive(Debug)]
struct ArchiveOperation<'a> {
    rotation: Mat3I,
    tau: RationalVector,
    irtranslation: RationalVector,
    traces: &'a [Trace],
}

/// Immutable continuous physical representation from the native PIR archive.
#[derive(Debug)]
pub struct ParametricSource {
    sg: u8,
    pir: u32,
    label: &'static str,
    rank: u8,
    sign_width: u8,
    /// Native arm order, each affine arm stored as (offset, α, β, γ).
    affine: &'static [[RationalVector; 4]],
    operations: &'static [ArchiveOperation<'static>],
}

/// Solver input shared by the static registry and the packed-corpus audit.
#[derive(Clone, Copy)]
struct ArchiveInput<'a> {
    sg: u8,
    pir: u32,
    sign_width: u8,
    affine: &'a [[RationalVector; 4]],
    operations: &'a [ArchiveOperation<'a>],
}

impl From<&'static ParametricSource> for ArchiveInput<'static> {
    fn from(s: &'static ParametricSource) -> Self {
        Self {
            sg: s.sg,
            pir: s.pir,
            sign_width: s.sign_width,
            affine: s.affine,
            operations: s.operations,
        }
    }
}

/// Native PIR columns, not Cartesian directions of an evaluated momentum.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ParameterSlot {
    Alpha,
    Beta,
    Gamma,
}

/// A registered continuous family with exactly `N` active parameter slots.
#[derive(Debug, Clone, Copy)]
pub struct ParametricFamily<const N: usize> {
    source: &'static ParametricSource,
    slots: [ParameterSlot; N],
}

impl<const N: usize> ParametricFamily<N> {
    pub const fn source(self) -> &'static ParametricSource {
        self.source
    }

    pub const fn slots(self) -> [ParameterSlot; N] {
        self.slots
    }

    fn expand(self, values: [Rat; N]) -> Vec3R {
        let mut parameters = [Rat::ZERO; 3];
        for (slot, value) in self.slots.into_iter().zip(values) {
            parameters[slot as usize] = value;
        }
        Vec3R::new(parameters)
    }
}

impl Catalog {
    /// Native archive identities do not depend on the catalogue's label convention.
    pub fn parametric_sources(self) -> &'static [ParametricSource] {
        let sg = self.group().get() as u8;
        let sources = archive_data::SOURCES;
        &sources[sources.partition_point(|s| s.sg < sg)..sources.partition_point(|s| s.sg <= sg)]
    }

    /// Look up a continuous PIR in this group. SG 1 uses the dedicated volume API.
    pub fn parametric<const N: usize>(
        self,
        pir: PirNumber,
    ) -> Result<ParametricFamily<N>, ParametricSubductionError> {
        let group = self.group();
        let source = parametric_source(group.get() as u8, pir.get())
            .ok_or(ParametricSubductionError::UnknownSource { group, pir })?;
        source.family()
    }
}

impl BoundEmbedding {
    /// Restrict a continuous source in native slot order, independently of the condensing row.
    ///
    /// ```
    /// use cryspglib::{SpaceGroupNumber, irrep::{LabelConvention::Cdml, archive::PirNumber,
    ///     isotropy::IsotropyDirection::Label, subduction::Rat}};
    /// let db = SpaceGroupNumber::new(3).unwrap().catalog(Cdml);
    /// let plane = db.parametric::<2>(PirNumber::new(51).unwrap())?;
    /// let embedding = db.embedding("GM1", Label("P1"))?;
    /// let (a, c) = (Rat::new(1, 4)?, Rat::new(1, 3)?);
    /// let report = embedding.subduce_parametric(plane, [a, c])?;
    /// assert_eq!(*report.parameters().as_array(), [a, Rat::ZERO, c]);
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// ```compile_fail,E0308
    /// use cryspglib::irrep::{BoundEmbedding, subduction::{Rat, star::decompose::parametric::ParametricFamily}};
    /// fn missing_coordinate(e: &BoundEmbedding, plane: ParametricFamily<2>) {
    ///     let _ = e.subduce_parametric(plane, [Rat::ZERO]);
    /// }
    /// ```
    pub fn subduce_parametric<const N: usize>(
        &self,
        family: ParametricFamily<N>,
        values: [Rat; N],
    ) -> Result<ParametricSubduction<'_>, ParametricSubductionError> {
        subduce_parametric_with_embedding(
            self.subgroup(),
            self.embedding(),
            family.source,
            family.expand(values),
        )
    }
}

impl ParametricSource {
    pub fn pir_number(&self) -> PirNumber {
        PirNumber::new(self.pir).expect("registered PIR number")
    }

    pub fn family<const N: usize>(
        &'static self,
    ) -> Result<ParametricFamily<N>, ParametricSubductionError> {
        use ParameterSlot::{Alpha, Beta, Gamma};
        let mut slots = [Alpha; 3];
        let mut count = 0;
        for slot in [Alpha, Beta, Gamma] {
            if self.affine[0][1 + slot as usize]
                .iter()
                .any(|[n, _]| *n != 0)
            {
                slots[count] = slot;
                count += 1;
            }
        }
        let slots =
            slots[..count]
                .try_into()
                .map_err(|_| ParametricSubductionError::ParameterCount {
                    pir: self.pir_number(),
                    requested: N,
                    actual: count,
                })?;
        Ok(ParametricFamily {
            source: self,
            slots,
        })
    }

    /// Parent space-group number.
    pub const fn parent_sg(&self) -> u8 {
        self.sg
    }
    /// Physical archive number (not a CIR number).
    pub const fn pir_irnumber(&self) -> u32 {
        self.pir
    }
    /// Exact native label.
    pub const fn label(&self) -> &'static str {
        self.label
    }
    /// Number of independent reciprocal-space coordinates.
    pub const fn rank(&self) -> u8 {
        self.rank
    }
}

/// Look up one explicitly shipped native continuous PIR by archive identity.
pub fn parametric_source(parent_sg: u8, pir_irnumber: u32) -> Option<&'static ParametricSource> {
    archive_data::SOURCES
        .binary_search_by_key(&(parent_sg, pir_irnumber), |s| (s.sg, s.pir))
        .ok()
        .map(|i| &archive_data::SOURCES[i])
}

fn vector(data: &RationalVector) -> Result<Vec3R, SubductionError> {
    let [x, y, z] = *data;
    let decode = |[n, d]: [i16; 2]| Rat::new(i128::from(n), i128::from(d));
    Ok(Vec3R::new([decode(x)?, decode(y)?, decode(z)?]))
}

fn wave_vector(arm: &[RationalVector; 4], parameters: &Vec3R) -> Result<Vec3R, SubductionError> {
    let mut v = *vector(&arm[0])?.as_array();
    for (slope, &parameter) in arm[1..].iter().zip(parameters.as_array()) {
        for (sum, &coefficient) in v.iter_mut().zip(vector(slope)?.as_array()) {
            *sum = sum.checked_add(coefficient.checked_mul(parameter)?)?;
        }
    }
    Ok(Vec3R::new(v))
}

fn archive_trace([re, im]: Trace) -> ExactComplex {
    let coeff = |data: [i16; 4]| Surd::new(data.map(i64::from), 8).expect("i16 eighths fit Surd");
    ExactComplex::new(coeff(re), coeff(im))
}

/// One nonzero contribution to a parent trace, before any floating evaluation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CharacterTerm {
    /// Index into the signed `ParametricSubduction::parent_arms` sequence.
    pub arm: usize,
    pub coefficient: ExactComplex,
    pub phase: Phase,
}

/// An exact sum of coefficients times rational phases in native arm order.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ParentCharacter(Vec<CharacterTerm>);

impl ParentCharacter {
    pub fn terms(&self) -> &[CharacterTerm] {
        &self.0
    }

    /// `None` if any nonzero summand requires roots outside the 24th roots of unity.
    pub fn exact_value(&self) -> Result<Option<ExactComplex>, ExactError> {
        let mut sum = ExactComplex::ZERO;
        for term in &self.0 {
            let Some(root) = term.phase.exact_value() else {
                return Ok(None);
            };
            sum = sum.checked_add(term.coefficient.checked_mul(root)?)?;
        }
        Ok(Some(sum))
    }
}

pub(super) struct ArchiveArmSource<'a> {
    source: ArchiveInput<'a>,
    lattice: &'a Lattice,
    arms: &'a [Vec3R],
    translations: &'a [(Vec3R, Vec3R)],
}

impl ArchiveInput<'_> {
    fn validated_translations(
        self,
        lattice: &Lattice,
    ) -> Result<Vec<(Vec3R, Vec3R)>, ParametricSubductionError> {
        let source = self;
        let translations = source
            .operations
            .iter()
            .map(|op| Ok((vector(&op.tau)?, vector(&op.irtranslation)?)))
            .collect::<Result<Vec<_>, SubductionError>>()?;
        let hall = strict_sg_hall_ops(source.sg)?;
        let mut seen = vec![false; source.operations.len()];
        let mismatch = || ParametricSubductionError::FrameMismatch {
            sg: source.sg,
            irnumber: source.pir,
        };
        for op in hall.operations {
            let mut rows = source
                .operations
                .iter()
                .enumerate()
                .filter(|(_, row)| row.rotation == op.rotation());
            let Some((i, _)) = rows.next() else {
                return Err(mismatch());
            };
            if rows.next().is_some() || !lattice.same_mod(op.translation(), &translations[i].0)? {
                return Err(mismatch());
            }
            seen[i] = true;
        }
        if seen.contains(&false) {
            return Err(mismatch());
        }
        Ok(translations)
    }
}

impl ArchiveArmSource<'_> {
    pub(super) fn dimension(&self, indices: &[usize]) -> Result<u32, StarError> {
        if let Some(&index) = indices.iter().find(|&&i| i >= self.arms.len()) {
            return Err(StarError::UnknownArmIndex {
                index,
                arms: self.arms.len(),
            });
        }
        Ok(indices.len() as u32 * u32::from(self.source.sign_width))
    }

    pub(super) fn full_character(&self, operation: &ExactSeitz) -> Result<Complex64, StarError> {
        self.character(0..self.arms.len(), operation)
    }

    pub(super) fn character(
        &self,
        indices: impl IntoIterator<Item = usize>,
        operation: &ExactSeitz,
    ) -> Result<Complex64, StarError> {
        let mut exact = ExactComplex::ZERO;
        let mut numerical = Complex64::ZERO;
        self.visit_terms(indices, operation, |term| {
            if let Some(z) = term.phase.exact_value() {
                exact = term.coefficient.checked_mul(z)?.checked_add(exact)?;
            } else {
                numerical += term.coefficient.to_complex() * term.phase.to_complex();
            }
            Ok(())
        })?;
        Ok(exact.to_complex() + numerical)
    }

    fn visit_terms(
        &self,
        indices: impl IntoIterator<Item = usize>,
        operation: &ExactSeitz,
        mut visit: impl FnMut(CharacterTerm) -> Result<(), ExactError>,
    ) -> Result<(), StarError> {
        let invalid = || StarError::OperationNotInParentGroup { sg: self.source.sg };
        let row = self
            .source
            .operations
            .iter()
            .position(|op| op.rotation == operation.rotation())
            .ok_or_else(invalid)?;
        let (tau, irtranslation) = &self.translations[row];
        let dt = operation.translation().checked_sub(tau)?;
        // Every archive cell translation belongs to the parent lattice, even when −dt overflows.
        if !dt.is_integral() && !self.lattice.contains(&dt)? {
            return Err(invalid());
        }
        let delta = dt.checked_add(irtranslation)?;
        for i in indices {
            let k = self.arms.get(i).ok_or(StarError::UnknownArmIndex {
                index: i,
                arms: self.arms.len(),
            })?;
            let [re, im] = self.source.operations[row].traces[i / 2];
            // A zero trace contributes exactly zero, also when arm permutations
            // specialize to equal momenta. Do not evaluate an unused phase.
            if re == [0; 4] && im == [0; 4] {
                continue;
            }
            let mut c = archive_trace([re, im]);
            if i % 2 != 0 {
                c = c.checked_conj().expect("negated i16 eighths fit Surd");
            }
            visit(CharacterTerm {
                arm: i,
                coefficient: c,
                phase: exact_bloch_phase(k, &delta)?,
            })
            .map_err(|_| SubductionError::RationalOverflow {
                operation: "exact archive trace",
            })?;
        }
        Ok(())
    }
}

/// Continuation and restriction of one archive PIR at exact parameters.
#[derive(Debug)]
pub struct ParametricSubduction<'a> {
    source: &'static ParametricSource,
    subgroup: &'a IsotropySubgroup,
    embedding: &'a SubgroupEmbedding,
    parameters: Vec3R,
    restriction: ArchiveRestriction,
}

#[derive(Debug)]
struct ArchiveRestriction {
    arms: Vec<Vec3R>,
    translations: Vec<(Vec3R, Vec3R)>,
    blocks: Vec<FullStarBlock>,
    operations: Vec<ExactSeitz>,
    direct: Vec<Complex64>,
    reconstructed: Vec<Complex64>,
}

impl<'a> ParametricSubduction<'a> {
    /// Source identity, independent of the fixed subgroup record.
    pub const fn source(&self) -> &'static ParametricSource {
        self.source
    }
    /// The fixed subgroup context.
    pub const fn subgroup(&self) -> &'a IsotropySubgroup {
        self.subgroup
    }
    /// The verified subgroup embedding.
    pub const fn embedding(&self) -> &'a SubgroupEmbedding {
        self.embedding
    }
    /// Native archive parameters (α, β, γ), including unused slots.
    pub const fn parameters(&self) -> &Vec3R {
        &self.parameters
    }
    /// Unreduced signed momenta in native arm order, + then − per raw slot.
    pub fn parent_arms(&self) -> &[Vec3R] {
        &self.restriction.arms
    }
    /// Exact signed-arm contributions at a parent operation, including its full translation.
    pub fn parent_character(&self, operation: &ExactSeitz) -> Result<ParentCharacter, StarError> {
        let native = ArchiveArmSource {
            source: self.source.into(),
            lattice: self.embedding.parent_lattice(),
            arms: self.parent_arms(),
            translations: &self.restriction.translations,
        };
        let mut terms = Vec::new();
        native.visit_terms(0..native.arms.len(), operation, |term| {
            terms.push(term);
            Ok(())
        })?;
        Ok(ParentCharacter(terms))
    }

    /// Solver blocks; their arm indices refer to parent_arms().
    pub fn blocks(&self) -> &[FullStarBlock] {
        &self.restriction.blocks
    }
    /// Translated subgroup verification operations in the parent frame.
    pub fn verification_operations(&self) -> &[ExactSeitz] {
        &self.restriction.operations
    }
    /// Direct native character and reconstructed child character, respectively.
    pub fn reconstruction(&self) -> (&[Complex64], &[Complex64]) {
        (&self.restriction.direct, &self.restriction.reconstructed)
    }
}

/// Restrict an archived physical carrier using the existing child-star solver.
///
/// The parameter vector is in native slots, not an already evaluated k point.
/// Equal momenta retain all indexed arm copies. If the child solver cannot
/// certify a complete target basis, its original error is propagated.
pub fn subduce_parametric_with_embedding<'a>(
    subgroup: &'a IsotropySubgroup,
    embedding: &'a SubgroupEmbedding,
    source: &'static ParametricSource,
    parameters: Vec3R,
) -> Result<ParametricSubduction<'a>, ParametricSubductionError> {
    let restriction = restrict_archive(subgroup, embedding, source.into(), parameters)?;
    Ok(ParametricSubduction {
        source,
        subgroup,
        embedding,
        parameters,
        restriction,
    })
}

fn restrict_archive(
    subgroup: &IsotropySubgroup,
    embedding: &SubgroupEmbedding,
    source: ArchiveInput<'_>,
    parameters: Vec3R,
) -> Result<ArchiveRestriction, ParametricSubductionError> {
    validate_record_and_embedding(subgroup, embedding)?;
    if source.sg != embedding.parent_sg() {
        return Err(StarError::EmbeddingParentMismatch {
            star_parent_sg: source.sg,
            embedding_parent_sg: embedding.parent_sg(),
        }
        .into());
    }
    let mut arms = Vec::with_capacity(2 * source.affine.len());
    for arm in source.affine {
        let k = wave_vector(arm, &parameters)?;
        arms.extend([k, k.checked_neg()?]);
    }
    let lattice = embedding.parent_lattice();
    let translations = source.validated_translations(lattice)?;
    let native = ArchiveArmSource {
        source,
        lattice,
        arms: &arms,
        translations: &translations,
    };
    let evaluator = ArmCharacterSource::Archive(&native);
    let folded_inputs = arms
        .iter()
        .map(|&wave_vector| FoldArm {
            wave_vector,
            dimension: usize::from(source.sign_width),
        })
        .collect::<Vec<_>>();
    let folded = fold_arms(embedding, source.sg, &folded_inputs)?;
    let child_cell = Lattice::new(exact_primitive_basis(embedding.subgroup_sg())?)?;
    let child_reciprocal = child_cell.reciprocal()?;
    let blocks = folded
        .iter()
        .map(|star| build_block(embedding, &evaluator, star, &child_cell, &child_reciprocal))
        .collect::<Result<Vec<_>, _>>()?;
    let expected = arms.len() as u32 * u32::from(source.sign_width);
    let found = blocks.iter().map(FullStarBlock::block_dimension).sum();
    if found != expected {
        return Err(FullStarError::TotalDimensionMismatch { expected, found }.into());
    }
    let operations = verification_operations(embedding)?;
    let (direct, reconstructed) = reconstruct_on(embedding, &evaluator, &blocks, &operations)?;
    Ok(ArchiveRestriction {
        arms,
        translations,
        blocks,
        operations,
        direct,
        reconstructed,
    })
}

#[cfg(test)]
#[test]
fn native_sg48_uses_archive_phase_and_both_complex_signs() {
    let source = parametric_source(48, 1868).expect("certified native PIR1868");
    let parent = Lattice::new(exact_primitive_basis(48).unwrap()).unwrap();
    let p = Vec3R::new([Rat::ZERO, Rat::new(1, 4).unwrap(), Rat::ZERO]);
    let k = wave_vector(&source.affine[0], &p).unwrap();
    let arms = [k, k.checked_neg().unwrap()];
    let input = ArchiveInput::from(source);
    let translations = input.validated_translations(&parent).unwrap();
    let native = ArchiveArmSource {
        source: input,
        lattice: &parent,
        arms: &arms,
        translations: &translations,
    };
    let op = &source.operations[2];
    assert_eq!(op.rotation, [[-1, 0, 0], [0, 1, 0], [0, 0, -1]]);
    let tau = vector(&op.tau).unwrap();
    let at_tau = ExactSeitz::new(op.rotation, tau);
    assert_eq!(
        native.full_character(&at_tau).unwrap(),
        Complex64::new(2.0, 0.0)
    );
    let translated = ExactSeitz::new(
        op.rotation,
        tau.checked_add(&Vec3R::from_ints([1, 0, 0])).unwrap(),
    );
    assert!((native.full_character(&translated).unwrap() + 2.0).norm() < 1e-12);
    assert!(matches!(
        native.full_character(&ExactSeitz::new(op.rotation, Vec3R::zero())),
        Err(StarError::OperationNotInParentGroup { sg: 48 })
    ));
    // This different row has point coefficient +i and ρ·k = 1/8.
    let op = &source.operations[5];
    let at_tau = ExactSeitz::new(op.rotation, vector(&op.tau).unwrap());
    let h = std::f64::consts::FRAC_1_SQRT_2;
    for (i, expected) in [Complex64::new(-h, h), Complex64::new(-h, -h)]
        .into_iter()
        .enumerate()
    {
        assert!((native.character([i], &at_tau).unwrap() - expected).norm() < 1e-12);
    }
}

#[cfg(test)]
fn hexagonal_self_context(sg: u8, ordinal: usize) -> IsotropySubgroup {
    use crate::irrep::{LabelConvention, isotropy};
    isotropy::isotropy_subgroups(sg, "GM1+", LabelConvention::Cdml)
        .unwrap()
        .into_iter()
        .find(|r| r.ordinal == ordinal)
        .unwrap()
}

#[cfg(test)]
#[test]
fn finite_hexagonal_targets_reconstruct_native_axis_restrictions() {
    use crate::irrep::subduction::SubductionComponent;

    for (source, (sg, ordinal, pir)) in hex_fixture::SOURCES
        .iter()
        .zip([(191, 9181, 8744), (194, 9746, 8942)])
    {
        assert_eq!((source.sg, source.pir), (sg, pir));
        // SG191-194 are registered continuous sources (R64 cohort); the finite
        // fixture below is still exercised through the explicit finite route.
        assert!(parametric_source(sg, pir).is_some());
        let context = hexagonal_self_context(sg, ordinal);
        let embedding = SubgroupEmbedding::from_isotropy_subgroup(&context).unwrap();
        for t in [
            Rat::new(1, 7).unwrap(),
            Rat::new(-2, 9).unwrap(),
            Rat::new(8, 7).unwrap(),
        ] {
            let p = Vec3R::new([Rat::ZERO, Rat::ZERO, t]);
            let report =
                subduce_parametric_with_embedding(&context, &embedding, source, p).unwrap();
            let [block] = report.blocks() else {
                panic!("one two-arm child star");
            };
            assert_eq!((block.star_size(), block.block_dimension()), (2, 24));
            assert!(block.points().iter().all(|p| p.arm_indices().len() == 12));
            let mut terms = block
                .targets()
                .iter()
                .map(|target| {
                    assert_eq!((target.ml, target.irnumber), (None, None));
                    assert!(matches!(
                        target.component,
                        SubductionComponent::Constructed { .. }
                    ));
                    (target.dimension, target.multiplicity)
                })
                .collect::<Vec<_>>();
            terms.sort_unstable();
            assert_eq!(terms, [(1, 1), (1, 1), (1, 1), (1, 1), (2, 2), (2, 2)]);
            if sg == 194 && t == Rat::new(1, 7).unwrap() {
                // The trivial normalized row is first in the generated order.
                // Unlike its regular-character sum, this row sees the screw phase.
                let term = block
                    .targets()
                    .iter()
                    .position(|t| {
                        matches!(
                            t.component,
                            SubductionComponent::Constructed { index: 0, .. }
                        )
                    })
                    .unwrap();
                let rotation = [[1, -1, 0], [1, 0, 0], [0, 0, 1]];
                let tau = Vec3R::new([Rat::ZERO, Rat::ZERO, Rat::new(1, 2).unwrap()]);
                let screw = ExactSeitz::new(rotation, tau);
                let mixed = ExactSeitz::new(
                    rotation,
                    tau.checked_add(&Vec3R::from_ints([2, -1, -1])).unwrap(),
                );
                // The folded representative is −1/7, but the table's section
                // uses its reduced k=6/7, which changes the fractional screw
                // phase by a sign (not the phase of any lattice translation).
                let negative = p.checked_neg().unwrap();
                assert_eq!(*block.q(), negative);
                assert_eq!(block.stored_k().get(2), Rat::new(6, 7).unwrap());
                let section = Complex64::from_polar(1., std::f64::consts::TAU * 3. / 7.);
                for (q, expected) in [(p, section.conj()), (negative, section)] {
                    assert!(
                        (block.target_little_character(term, &q, &screw).unwrap() - expected)
                            .norm()
                            < 1e-12
                    );
                    assert!(
                        (block.target_little_character(term, &q, &mixed).unwrap()
                            - expected.conj())
                        .norm()
                            < 1e-12
                    );
                }
            }
            let (native, reproduced) = report.reconstruction();
            for ((op, &actual), &rebuilt) in report
                .verification_operations()
                .iter()
                .zip(native)
                .zip(reproduced)
            {
                let z = op.translation().get(2);
                let expected = if op.rotation() == IDENTITY_ROTATION {
                    24.0 * (std::f64::consts::TAU
                        * t.checked_mul(z).unwrap().principal_angle().to_f64())
                    .cos()
                } else {
                    0.0
                };
                assert!((actual - expected).norm() < 1e-10);
                assert!((rebuilt - expected).norm() < 1e-10);
            }
        }
    }
}

#[cfg(test)]
#[test]
fn finite_hexagonal_twist_agrees_with_named_a_targets() {
    use super::catalogue::{finite_projective_targets, table_character_value};

    let context = hexagonal_self_context(194, 9746);
    let embedding = SubgroupEmbedding::from_isotropy_subgroup(&context).unwrap();
    let q = Vec3R::new([Rat::ZERO, Rat::ZERO, Rat::new(1, 2).unwrap()]);
    let reciprocal = embedding.parent_lattice().reciprocal().unwrap();
    let finite = finite_projective_targets(194, &q, &reciprocal).unwrap();
    let named =
        subduce_parametric_with_embedding(&context, &embedding, &hex_fixture::SOURCES[1], q)
            .unwrap();
    let [block] = named.blocks() else {
        panic!("one A-point momentum");
    };
    assert_eq!(block.star_size(), 1);
    let mut dimensions = finite.iter().map(|t| t.dimension).collect::<Vec<_>>();
    dimensions.sort_unstable();
    assert_eq!(dimensions, [2, 2, 4]);
    assert_eq!(block.targets().len(), finite.len());
    let mut identities = block
        .targets()
        .iter()
        .map(|t| (t.irnumber, t.ml))
        .collect::<Vec<_>>();
    identities.sort_unstable();
    assert_eq!(
        identities,
        [
            (Some(9705), Some("A1")),
            (Some(9706), Some("A2")),
            (Some(9707), Some("A3"))
        ]
    );
    let mut seen = vec![false; finite.len()];
    for (i, named_target) in block.targets().iter().enumerate() {
        assert!(named_target.ml.is_some());
        assert_eq!(u32::from(named_target.dimension), named_target.multiplicity);
        let found = finite
            .iter()
            .enumerate()
            .filter(|(_, t)| t.dimension == named_target.dimension)
            .filter(|(_, t)| {
                named.verification_operations().iter().all(|op| {
                    let a = block.target_character(i, op).unwrap();
                    let b = table_character_value(&t.constants, &q, op).unwrap();
                    (a - b).norm() < 1e-10
                })
            })
            .map(|(index, _)| index)
            .collect::<Vec<_>>();
        let [index] = found[..] else {
            panic!("expected a unique certified character for {named_target:?}, got {found:?}");
        };
        assert!(!seen[index]);
        seen[index] = true;
    }
    assert!(seen.iter().all(|x| *x));
}
